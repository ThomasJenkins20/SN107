"""Translate BAM characteristics into conservative GATK starting defaults."""
def make_policy(data):
    c = data["characteristics"]
    repetitive = float(c["repetitiveness"]["value"] or 0)
    mapping = float(c["mappability"]["value"] or 0)
    quality = c["read_quality"]["value"] or {}
    mean_bq = float(quality.get("mean_base_quality", 20))
    mean_mapq = float(quality.get("mean_mapq", 20))
    return {
        "min_base_quality_score": max(6, min(25, round(mean_bq * 0.35))),
        "min_mapping_quality_score": max(10, min(40, round(mean_mapq * (0.65 if mapping < .9 else .45)))),
        "base_quality_score_threshold": max(8, min(25, round(mean_bq * 0.5))),
        "min_pruning": 3 if repetitive > .15 else 2,
        "max_alternate_alleles": 4 if repetitive > .15 else 6,
        "max_reads_per_alignment_start": 30 if repetitive > .15 else 50
    }
