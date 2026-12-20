package workflow

import (
	"crypto/sha256"
	"fmt"
	"slices"
	"sort"

	mpc_core "github.com/hhcho/mpc-core"
	securecrypto "github.com/hhcho/sfgwas/crypto"
	"github.com/hhcho/sfgwas/mpc"
	"github.com/hhcho/sfgwas/rvas/protocol"
	"github.com/tuneinsight/lattigo/v6/schemes/ckks"
)

const (
	partyCount       = 3
	mpcFieldBits     = 256
	divSqrtMaxLength = 64
)

type session struct {
	networks   []*mpc.Network
	heContext  *securecrypto.CryptoParams
	mpcObjects []*mpc.MPC
	metrics    *metricRecorder
	dataParams []protocol.DataParams
}

func exchangePublicParameters(
	network interface {
		SendInt(int, int)
		ReceiveInt(int) int
		SendIntVector([]uint64, int)
		ReceiveIntVector(int, int) []uint64
	},
	partyID int,
	localSampleCount int,
	localCohortSize int,
	localCovariateCount int,
	chromosomes []ChromosomeInput,
) (nA, nB, cohortN, covariateCount int, err error) {
	var countA, countB int
	if partyID == auxiliaryPartyID {
		countA = network.ReceiveInt(cohortAPartyID)
		countB = network.ReceiveInt(cohortBPartyID)
		// Send both counts before validating so every party can stop on mismatch.
		for _, peer := range []int{cohortAPartyID, cohortBPartyID} {
			network.SendInt(countA, peer)
			network.SendInt(countB, peer)
		}
	} else {
		network.SendInt(localCovariateCount, auxiliaryPartyID)
		countA = network.ReceiveInt(auxiliaryPartyID)
		countB = network.ReceiveInt(auxiliaryPartyID)
	}
	if countA <= 0 || countB <= 0 || countA != countB {
		return 0, 0, 0, 0, fmt.Errorf("covariate count mismatch or invalid count: party 1=%d, party 2=%d", countA, countB)
	}

	switch partyID {
	case auxiliaryPartyID:
		nA = network.ReceiveInt(cohortAPartyID)
		nB = network.ReceiveInt(cohortBPartyID)
		network.SendInt(nB, cohortAPartyID)
		network.SendInt(nA, cohortBPartyID)
		cohortA := network.ReceiveInt(cohortAPartyID)
		cohortB := network.ReceiveInt(cohortBPartyID)
		network.SendInt(cohortB, cohortAPartyID)
		network.SendInt(cohortA, cohortBPartyID)
		cohortN = cohortA + cohortB

		for index := range chromosomes {
			geneCount := network.ReceiveInt(cohortAPartyID)
			variantCounts := network.ReceiveIntVector(
				geneCount,
				cohortAPartyID,
			)
			genes := make([]protocol.Gene, geneCount)
			for geneIndex, variantCount := range variantCounts {
				genes[geneIndex].VariantCount = int(variantCount)
			}
			chromosomes[index].Genes = genes
		}
	case cohortAPartyID:
		nA = localSampleCount
		network.SendInt(nA, auxiliaryPartyID)
		nB = network.ReceiveInt(auxiliaryPartyID)
		network.SendInt(localCohortSize, auxiliaryPartyID)
		cohortN = localCohortSize + network.ReceiveInt(auxiliaryPartyID)

		for _, chromosome := range chromosomes {
			variantCounts := make([]uint64, len(chromosome.Genes))
			for index, gene := range chromosome.Genes {
				variantCounts[index] = uint64(gene.VariantCount)
			}
			network.SendInt(len(variantCounts), auxiliaryPartyID)
			network.SendIntVector(variantCounts, auxiliaryPartyID)
		}
	case cohortBPartyID:
		nB = localSampleCount
		network.SendInt(nB, auxiliaryPartyID)
		nA = network.ReceiveInt(auxiliaryPartyID)
		network.SendInt(localCohortSize, auxiliaryPartyID)
		cohortN = localCohortSize + network.ReceiveInt(auxiliaryPartyID)
	}

	return nA, nB, cohortN, countA, nil
}

// Check the pass order before any cutoff-dependent MPC operations, even with
// pre-existing keys. Notify both sites before returning on a mismatch.
func checkAnalysisPasses(network *mpc.Network, partyID int, passes []analysisPass) error {
	// Use a fixed message size even if sites configure different numbers of passes.
	digest := sha256.Sum256([]byte(fmt.Sprint(passes)))
	values := make([]uint64, len(digest))
	for i, b := range digest {
		values[i] = uint64(b)
	}
	mismatch := 0
	if partyID == auxiliaryPartyID {
		for _, peer := range []int{cohortAPartyID, cohortBPartyID} {
			other := network.ReceiveIntVector(len(values), peer)
			if !slices.Equal(values, other) {
				mismatch = 1
			}
		}
		network.SendInt(mismatch, cohortAPartyID)
		network.SendInt(mismatch, cohortBPartyID)
	} else {
		network.SendIntVector(values, auxiliaryPartyID)
		mismatch = network.ReceiveInt(auxiliaryPartyID)
	}
	if mismatch != 0 {
		return fmt.Errorf("global_max_maf and min_mac must match across all parties in the same order")
	}
	return nil
}

func openSession(
	config *Config,
	partyID int,
	input *PartyInput,
	sharedKeysPath string,
	networks []*mpc.Network,
	metrics *metricRecorder,
) (*session, error) {
	if sharedKeysPath == "" {
		return nil, fmt.Errorf("shared keys path is required")
	}

	literal, err := securecrypto.ResolveCKKSParametersLiteral(config.CKKS)
	if err != nil {
		return nil, err
	}
	heParameters, err := ckks.NewParametersFromLiteral(literal)
	if err != nil {
		return nil, err
	}
	mpc.InitializeParallelPRG(sharedKeysPath, networks, partyID, partyCount)

	parallelNetworks := mpc.ParallelNetworks(networks)
	for _, network := range networks {
		network.EnableLogging()
	}

	done := metrics.start(
		"sample_count_exchange",
		0,
		parallelNetworks,
	)
	if err := checkAnalysisPasses(networks[0], partyID, config.analysisPasses()); err != nil {
		return nil, err
	}
	nA, nB, cohortN, covariateCount, err := exchangePublicParameters(
		networks[0],
		partyID,
		input.SampleCount,
		input.CohortSize,
		len(config.CovariateColumns),
		input.Chromosomes,
	)
	done()
	if err != nil {
		return nil, err
	}

	for index, chromosome := range input.Chromosomes {
		if chromosome.CryptoParams.Slots != 0 {
			continue
		}
		dataParams := protocol.DataParams{
			Genes:          chromosome.Genes,
			C:              covariateCount + 1,
			PhenotypeCount: len(config.PhenotypeColumns),
		}
		cryptoParams, err := protocol.BuildCryptoParams(
			dataParams,
			config.Probes,
			heParameters.MaxSlots(),
		)
		if err != nil {
			return nil, err
		}
		input.Chromosomes[index].CryptoParams = cryptoParams
	}
	galoisElements := requiredGaloisElements(
		heParameters,
		input.Chromosomes,
	)

	dataParams := make(
		[]protocol.DataParams,
		len(input.Chromosomes),
	)
	for index, chromosome := range input.Chromosomes {
		dataParams[index] = protocol.DataParams{
			Genes:          chromosome.Genes,
			NA:             nA,
			NB:             nB,
			N:              nA + nB,
			CohortN:        cohortN,
			C:              covariateCount + 1,
			PhenotypeCount: len(config.PhenotypeColumns),
		}
	}

	done = metrics.start("collective_setup", 0, parallelNetworks)
	heContext := parallelNetworks.CollectiveInit(
		&heParameters,
		mpcFieldBits,
		true,
		galoisElements,
	)
	metrics.addDuration("pubkey_gen", 0, mpc.SetupTiming.PubKey)
	metrics.addDuration("relin_key_gen", 0, mpc.SetupTiming.RelinKey)
	metrics.addDuration("rotkey_gen", 0, mpc.SetupTiming.RotKey)
	mpcObjects := mpc.InitParallelMPCEnv(
		networks,
		mpc_core.LElem256Zero,
		config.DataBits,
		config.FractionalBits,
	)

	booleanShares := mpcObjects[0].GetBooleanShareFlag()
	for _, mpcObject := range mpcObjects {
		mpcObject.SetHubPid(cohortAPartyID)
		mpcObject.SetBooleanShareFlag(booleanShares)
		mpcObject.SetDivSqrtMaxLen(divSqrtMaxLength)
	}
	done()

	return &session{
		networks:   networks,
		heContext:  heContext,
		mpcObjects: mpcObjects,
		metrics:    metrics,
		dataParams: dataParams,
	}, nil
}

func requiredGaloisElements(
	heParameters ckks.Parameters,
	chromosomes []ChromosomeInput,
) []uint64 {
	unique := make(map[uint64]struct{})

	for _, chromosome := range chromosomes {
		cryptoParams := chromosome.CryptoParams

		for _, batch := range cryptoParams.Batches {
			nu := cryptoParams.Slots / batch.W
			for _, element := range heParameters.GaloisElementsForInnerSum(
				nu,
				batch.W,
			) {
				unique[element] = struct{}{}
			}
		}

		for _, element := range protocol.GtGTransformGaloisElements(
			heParameters,
			cryptoParams,
		) {
			unique[element] = struct{}{}
		}
	}

	elements := make([]uint64, 0, len(unique))
	for element := range unique {
		elements = append(elements, element)
	}
	sort.Slice(elements, func(left, right int) bool {
		return elements[left] < elements[right]
	})

	return elements
}
