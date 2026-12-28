#!/usr/bin/env python3
"""Extract recommendation-oriented characteristics from one historical round."""
import argparse, json, math, statistics, sys
from pathlib import Path
try:
    import pysam
except ImportError:
    raise SystemExit("pysam is required: python -m pip install pysam")

DESC = {
    "repetitiveness": "반복서열 또는 정렬 불안정성이 의심되는 정도",
    "gc_content": "분석 구간의 참조서열에서 G와 C가 차지하는 비률",
    "gc_depth_bias": "GC 함량에 따라 읽기 깊이가 치우치는 정도",
    "mappability": "read가 하나의 참조 위치에 안정적으로 배치되는 정도",
    "read_quality": "염기 품질과 정렬 품질을 종합한 읽기 신뢰도",
    "analysis_purpose": "변이 분석을 수행하는 목적; BAM만으로 자동 확정할 수 없음",
    "analysis_environment": "참조·염색체·플랫폼·paired-end 분석 환경 정보"
}

def item(value, unit, key):
    return {"value": value, "unit": unit, "description_ko": DESC[key]}

def find_round(samples, rid):
    direct = Path(samples) / rid
    if (direct / "input.bam").is_file(): return direct
    for meta in Path(samples).glob("*/metadata.json"):
        try: data = json.loads(meta.read_text())
        except (OSError, json.JSONDecodeError): continue
        if data.get("round_id") == rid: return meta.parent
    return None

def main():
    p = argparse.ArgumentParser(description="Extract recommendation characteristics from one round BAM")
    p.add_argument("--round-id", required=True); p.add_argument("--samples", default="samples")
    p.add_argument("--reference", help="reference FASTA; defaults to datasets/reference/<chrom>/<chrom>.fa")
    p.add_argument("--purpose", default="unknown", choices=("discovery", "genotyping", "sensitivity", "unknown"))
    p.add_argument("--output-dir", default="bam_characteristics/results"); p.add_argument("--force", action="store_true")
    a = p.parse_args(); directory = find_round(a.samples, a.round_id)
    if directory is None: p.error(f"round not found: {a.round_id}")
    metadata = json.loads((directory / "metadata.json").read_text()); region = metadata.get("region")
    if not region or ":" not in region: p.error("metadata.json has no valid region")
    chrom = region.split(":", 1)[0]; reference = Path(a.reference) if a.reference else Path("datasets/reference") / chrom / f"{chrom}.fa"
    if not reference.is_file(): p.error(f"reference FASTA not found: {reference}")
    output = Path(a.output_dir) / f"{a.round_id}.json"; output.parent.mkdir(parents=True, exist_ok=True)
    if output.is_file() and not a.force: print(f"SKIP {output}"); return 0
    bam_path = directory / "input.bam"; bam = pysam.AlignmentFile(str(bam_path), "rb")
    ref = pysam.FastaFile(str(reference)); sequence = ref.fetch(chrom, int(region.split(":")[1].split("-")[0])-1, int(region.split("-")[1]))
    gc = (sequence.upper().count("G") + sequence.upper().count("C")) / max(1, len(sequence))
    total=mapped=low_mapq=duplicates=secondary=supplementary=proper=paired=0; mapqs=[]; baseqs=[]; lengths=[]; inserts=[]; softclip=0; mismatch=0; depths=[]
    for read in bam.fetch(region=region):
        total += 1; paired += read.is_paired; proper += read.is_proper_pair; duplicates += read.is_duplicate; secondary += read.is_secondary; supplementary += read.is_supplementary
        if read.is_unmapped: continue
        mapped += 1; mapqs.append(read.mapping_quality); low_mapq += read.mapping_quality < 20; lengths.append(read.query_length or 0)
        if read.is_paired and read.template_length: inserts.append(abs(read.template_length))
        if read.query_qualities is not None: baseqs.extend(read.query_qualities)
        for op, n in read.cigartuples or []:
            softclip += n if op == 4 else 0; mismatch += n if op == 8 else 0
    bam.close(); ref.close()
    mean_mapq=statistics.mean(mapqs) if mapqs else 0; mean_bq=statistics.mean(baseqs) if baseqs else 0
    mapped_fraction=mapped/max(1,total); low_mapq_fraction=low_mapq/max(1,mapped); duplicate_fraction=duplicates/max(1,total)
    repeat=min(1.0, 0.45*low_mapq_fraction + 0.25*duplicate_fraction + 0.2*(softclip/max(1,mapped)) + 0.1*(secondary+supplementary)/max(1,total))
    mappability=max(0.0, min(1.0, mapped_fraction*(1-low_mapq_fraction)*(1-(secondary+supplementary)/max(1,total))))
    result={"round_id":a.round_id,"region":region,"bam":str(bam_path),"reference":str(reference),"characteristics":{
      "repetitiveness":item(repeat,"score","repetitiveness"),"gc_content":item(gc,"fraction","gc_content"),
      "gc_depth_bias":item(None,"not_computed","gc_depth_bias"),"mappability":item(mappability,"score","mappability"),
      "read_quality":item({"mean_mapq":mean_mapq,"mean_base_quality":mean_bq,"mean_read_length":statistics.mean(lengths) if lengths else 0,"duplicate_fraction":duplicate_fraction,"proper_pair_fraction":proper/max(1,paired)},"summary","read_quality"),
      "analysis_purpose":item(a.purpose,"category","analysis_purpose"),"analysis_environment":item({"chromosome":chrom,"reference_build":metadata.get("reference_build"),"platform":metadata.get("platform"),"paired_end":bool(paired)},"metadata","analysis_environment")},
      "raw_counts":{"total_reads":total,"mapped_reads":mapped,"low_mapq_reads":low_mapq,"duplicates":duplicates,"secondary":secondary,"supplementary":supplementary,"softclip_bases":softclip,"mismatch_bases":mismatch}}
    output.write_text(json.dumps(result, indent=2, ensure_ascii=False)+"\n"); print(f"SAVED {output}"); return 0
if __name__ == "__main__": raise SystemExit(main())
