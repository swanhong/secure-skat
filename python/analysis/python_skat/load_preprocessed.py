import math
import gzip
from dataclasses import dataclass, replace
from pathlib import Path

import numpy as np


@dataclass(frozen=True)
class PlainInput:
    directory_a: Path
    directory_b: Path
    genes: list[str]
    public_variant_counts: list[int]
    sample_count_a: int
    sample_count_b: int
    covariates: np.ndarray
    phenotypes: np.ndarray
    # Per gene, which public/private columns pass the global MAF filter (None = no filter).
    keep_public: list[np.ndarray] | None = None
    keep_private: list[np.ndarray] | None = None
    local: bool = False
    private_variant_counts: list[int] | None = None


def read_count_lines(path: Path) -> list[np.ndarray]:
    return [np.array(line.split(), dtype=float) for line in path.read_text().split("\n")[:-1]]


def global_maf_keep(input_data: PlainInput, threshold: float) -> PlainInput:
    """Apply the same MAF rule to joint or standalone ALL-cohort counts."""
    a, b = input_data.directory_a / "A", input_data.directory_b / "B"
    cohort_n = int((a / "cohort_size.txt").read_text())
    counts = read_count_lines(a / "allele_counts.txt")
    private_counts = [np.empty(0) for _ in input_data.genes]
    if not input_data.local:
        cohort_n += int((b / "cohort_size.txt").read_text())
        counts_b = read_count_lines(b / "allele_counts.txt")
        if len(counts) != len(counts_b) or any(x.shape != y.shape for x, y in zip(counts, counts_b)):
            raise ValueError("A/B allele count dimensions differ")
        counts = [x + y for x, y in zip(counts, counts_b)]
        private_counts = read_count_lines(b / "private_allele_counts.txt")
    if cohort_n <= 0:
        raise ValueError("ALL cohort size must be positive")
    low, high = math.floor(threshold * 2 * cohort_n), math.ceil((1 - threshold) * 2 * cohort_n)
    def keep(values):
        return (values <= low) | (values >= high)
    public = [keep(x) for x in counts]
    private = [keep(x) for x in private_counts]
    if len(public) != len(input_data.genes) or len(private) != len(input_data.genes):
        raise ValueError("allele count files do not match genes.txt")
    if any(len(values) != size for values, size in zip(public, input_data.public_variant_counts)):
        raise ValueError("allele count columns do not match block_sizes.txt")
    return replace(input_data, keep_public=public, keep_private=private)


def read_text_matrix(path: Path) -> np.ndarray:
    return np.loadtxt(path, ndmin=2)


def read_plain_input(directory_a: Path, directory_b: Path | None = None, *, local: bool = False) -> PlainInput:
    if local and directory_b is not None:
        raise ValueError("local analysis accepts one site only")
    directory_a = directory_a.resolve(strict=True)
    directory_b = directory_a if directory_b is None else directory_b.resolve(strict=True)
    for name in ("genes.txt", "block_sizes.txt", "public_variants.tsv"):
        if directory_b != directory_a and (directory_a / name).read_bytes() != (directory_b / name).read_bytes():
            raise ValueError(f"A/B input mismatch: {name}")
    genes = (directory_a / "genes.txt").read_text().splitlines()
    public_variant_counts = [
        int(value)
        for value in (directory_a / "block_sizes.txt").read_text().split()
    ]
    if len(genes) != len(public_variant_counts):
        raise ValueError("genes.txt and block_sizes.txt have different lengths")

    covariates_a = read_text_matrix(directory_a / "A/cov.txt")
    covariates_b = (np.empty((0, covariates_a.shape[1])) if local
                    else read_text_matrix(directory_b / "B/cov.txt"))
    phenotypes_a = read_text_matrix(directory_a / "A/pheno.txt")
    phenotypes_b = (np.empty((0, phenotypes_a.shape[1])) if local
                    else read_text_matrix(directory_b / "B/pheno.txt"))
    return PlainInput(
        local=local,
        directory_a=directory_a,
        directory_b=directory_b,
        genes=genes,
        public_variant_counts=public_variant_counts,
        sample_count_a=covariates_a.shape[0],
        sample_count_b=covariates_b.shape[0],
        covariates=np.vstack((covariates_a, covariates_b)),
        phenotypes=np.vstack((phenotypes_a, phenotypes_b)),
        private_variant_counts=(None if local else [len(x) for x in
            read_count_lines(directory_b / "B/private_allele_counts.txt")]),
    )


def read_dosages(path: Path, rows: int, columns: int, *, dtype=np.float64) -> np.ndarray:
    if rows < 0 or columns < 0:
        raise ValueError("genotype dimensions must be known before decoding")
    expected = rows * columns
    base = Path(str(path).removesuffix(".gz"))
    try:
        stream = gzip.open(str(base) + ".gz", "rb")
    except FileNotFoundError:
        stream = base.open("rb")
    with stream:
        raw = stream.read(expected + 1)
    if len(raw) != expected:
        raise ValueError(f"{path}: decoded {len(raw)} bytes, expected {expected}")
    return np.frombuffer(raw, dtype=np.int8).reshape(rows, columns).astype(dtype, copy=False)


def read_gene_genotype(input_data: PlainInput, gene_index: int) -> np.ndarray:
    block = f"block.{gene_index}.bin"
    public_count = input_data.public_variant_counts[gene_index]
    public_a = read_dosages(
        input_data.directory_a / "A/geno" / block,
        input_data.sample_count_a,
        public_count,
    )
    if input_data.local:
        return (public_a if input_data.keep_public is None
                else public_a[:, input_data.keep_public[gene_index]])
    public_b = read_dosages(
        input_data.directory_b / "B/geno" / block,
        input_data.sample_count_b,
        public_count,
    )
    private_b = read_dosages(
        input_data.directory_b / "B/private" / block,
        input_data.sample_count_b,
        input_data.private_variant_counts[gene_index],
    )
    if input_data.keep_public is not None:
        public_a = public_a[:, input_data.keep_public[gene_index]]
        public_b = public_b[:, input_data.keep_public[gene_index]]
        private_b = private_b[:, input_data.keep_private[gene_index]]
    private_a = np.zeros(
        (input_data.sample_count_a, private_b.shape[1]),
        dtype=np.float64,
    )
    return np.vstack(
        (
            np.hstack((public_a, private_a)),
            np.hstack((public_b, private_b)),
        )
    )
