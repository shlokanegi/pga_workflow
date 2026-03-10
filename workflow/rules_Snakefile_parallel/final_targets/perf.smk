def get_performance_evaluation_targets(wildcards=None):
    """Returns list of performance evaluation output files"""
    outputs = []
    if config.get('PERFORMANCE_EVALUATION', False):
        outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/performance/benchmark_stats.tsv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
        outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/performance", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
    return outputs
