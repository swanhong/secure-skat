from pathlib import Path
import tomllib
import math


def normalize_chromosomes(values: list[int | str]) -> list[int]:
    if not isinstance(values, list) or not values:
        raise ValueError('chromosomes must be a nonempty integer list or ["all"]')
    if values == ["all"]:
        return list(range(1, 23))
    if any(type(value) is not int or not 1 <= value <= 22 for value in values):
        raise ValueError('chromosomes must contain integers from 1 to 22 or exactly ["all"]')
    if len(set(values)) != len(values):
        raise ValueError("chromosomes must not contain duplicates")
    return values.copy()


def analysis_passes(config: dict) -> list[tuple[str, float, str, int]]:
    """(ancestry, global_max_maf, output subdirectory, min_mac) per analysis."""
    thresholds = config.get("global_max_maf")
    if not isinstance(thresholds, list) or not thresholds:
        raise ValueError("global_max_maf must contain at least one threshold")
    if any(not math.isfinite(t) or not 0 < t <= 0.5 for t in thresholds) or len(set(thresholds)) != len(thresholds):
        raise ValueError("global_max_maf must contain distinct values in (0, 0.5]")
    cutoffs = config.get("min_mac", [5])
    if (not isinstance(cutoffs, list) or not cutoffs
            or any(type(k) is not int or k < 0 for k in cutoffs) or len(set(cutoffs)) != len(cutoffs)):
        raise ValueError("min_mac must contain distinct non-negative integers")
    return [
        (ancestry, threshold, f"{ancestry}/maf{threshold!r}" + (f"_mac{k}" if k else ""), k)
        for ancestry in config["ancestries"]
        for threshold in thresholds
        for k in cutoffs
    ]


def analysis_groups(config: dict) -> list[tuple[str, float, str]]:
    """Preserve the existing three-column interface for result readers."""
    return [p[:3] for p in analysis_passes(config)]


def load_party_config(directory: Path, party_id: int = 1) -> dict:
    config = {}
    local_name = "configLocal.toml"
    if not (directory / local_name).exists():
        local_name = f"configLocal.Party{party_id}.toml"
    for name in (
        "configGlobal.toml",
        local_name,
        "configPrepare.toml",
    ):
        with (directory / name).open("rb") as config_file:
            config.update(tomllib.load(config_file))
    config["chromosomes"] = normalize_chromosomes(config["chromosomes"])
    config["ancestries"] = [ancestry.strip().upper() for ancestry in config["ancestries"]]
    config.setdefault("min_mac", [5])
    analysis_groups(config)
    return config
