package workflow

import (
	"errors"
	"fmt"
	"path/filepath"
	"strconv"
	"time"
)

func (recorder *metricRecorder) snapshotEvents() []metricEvent {
	recorder.eventsMu.Lock()
	defer recorder.eventsMu.Unlock()
	return append([]metricEvent(nil), recorder.events...)
}

// since separates one MAF pass from the cumulative ancestry metrics. Call only
// after all chromosome workers have finished.
func (recorder *metricRecorder) since(before []metricEvent) *metricRecorder {
	pass := newMetricRecorder(recorder.process, recorder.ancestry, false)
	for _, event := range recorder.snapshotEvents() {
		for _, previous := range before {
			if previous.stage == event.stage && previous.chromosome == event.chromosome {
				event.duration -= previous.duration
				event.sentBytes -= previous.sentBytes
				event.receivedBytes -= previous.receivedBytes
				event.count -= previous.count
				break
			}
		}
		if event.count > 0 {
			pass.events = append(pass.events, event)
		}
	}
	return pass
}

func writeAnalysisCheckpoint(runDir, ancestry string, threshold float64, minMAC, partyID int,
	startedAt time.Time, metrics *metricRecorder, resultErr error,
) error {
	finishedAt := time.Now()
	directory := filepath.Join(runDir, "metrics", analysisLabel(ancestry, threshold, minMAC))
	metricsErr := metrics.writeCSV(filepath.Join(directory, fmt.Sprintf("metrics_party%d.csv", partyID)))
	peakRSS, memoryErr := currentProcessPeakRSSBytes()
	checkpointErr := errors.Join(resultErr, metricsErr, memoryErr)
	status, errorText := "completed", ""
	if checkpointErr != nil {
		status, errorText = "save_failed", checkpointErr.Error()
	}
	var chromosomeDuration time.Duration
	var sent, received uint64
	for _, event := range metrics.events {
		// Child stage timers/counters overlap; only sum the inclusive parents.
		if event.stage == "chromosome_total" {
			chromosomeDuration += event.duration
			sent += event.sentBytes
			received += event.receivedBytes
		}
	}
	resultsPath := ""
	if partyID != auxiliaryPartyID {
		resultsPath = filepath.Join(runDir, "secure", analysisLabel(ancestry, threshold, minMAC), "all_secure_results.csv")
	}
	peakText := ""
	if memoryErr == nil {
		peakText = strconv.FormatUint(peakRSS, 10)
	}
	summaryErr := writeCSV(filepath.Join(directory, fmt.Sprintf("summary_party%d.csv", partyID)), []string{
		"party", "ancestry", "global_max_maf", "status", "started_at_utc", "finished_at_utc",
		"duration_seconds", "chromosome_seconds", "sent_bytes", "received_bytes",
		"process_peak_rss_bytes", "results_csv", "error",
	}, [][]string{{
		strconv.Itoa(partyID), ancestry, strconv.FormatFloat(threshold, 'g', -1, 64), status,
		startedAt.UTC().Format(time.RFC3339Nano), finishedAt.UTC().Format(time.RFC3339Nano),
		strconv.FormatFloat(finishedAt.Sub(startedAt).Seconds(), 'f', 9, 64),
		strconv.FormatFloat(chromosomeDuration.Seconds(), 'f', 9, 64),
		strconv.FormatUint(sent, 10), strconv.FormatUint(received, 10), peakText, resultsPath, errorText,
	}})
	return errors.Join(checkpointErr, summaryErr)
}
