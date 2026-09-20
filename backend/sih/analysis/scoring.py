from collections import defaultdict

from sih.config import load_config


def score_evidence(items, config: dict | None = None):
    cfg = config or load_config("scoring")
    positive, negative = defaultdict(float), defaultdict(float)
    contributions = []
    for item in items:
        raw = cfg["weights"].get(item.code, 0) * min(1.0, max(0.0, item.value))
        bucket = positive if raw >= 0 else negative
        cap = cfg["group_caps"].get(item.group, 100)
        applied = min(abs(raw), max(0, cap - bucket[item.group]))
        bucket[item.group] += applied
        contributions.append(applied if raw >= 0 else -applied)
    total = max(0, min(100, sum(contributions)))
    return round(total, 2), contributions


def classify(items, score: float, config: dict | None = None) -> str:
    codes = {x.code for x in items}
    if codes & {"possible_frameshift", "dna_single_indel"}:
        return "POSSIBLE SEQUENCING ERROR"
    if codes & {"possible_stop", "dna_internal_stop"}:
        return "PSEUDOGENE/GENE DECAY"
    complement = bool(codes & {"complementary_hmm", "complementary_homology"})
    configuration = config or load_config("scoring")
    groups = {x.group for x in items if configuration["weights"].get(x.code, 0) > 0 and x.value > 0}
    cfg = configuration["classification"]
    if (
        complement
        and "opposite_strand" not in codes
        and score >= cfg["likely_score"]
        and len(groups) >= cfg["minimum_independent_groups"]
    ):
        return "LIKELY NATURAL SPLIT INTEIN"
    if complement and score >= cfg["possible_score"]:
        return "POSSIBLE NATURAL SPLIT INTEIN"
    return "FRACTURED GENE, INTEIN EVIDENCE WEAK" if "reconstruction" in codes else "UNCERTAIN"
