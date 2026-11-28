def get_sequences(sample_id):
    return config["SEQUENCES"][sample_id]

rule parse_gaf:
	output:
		file="results/alignment/{sample_id}/{reads_file}.processed.gaf" 
	input:
		script="workflow/scripts/parse_gaf.py",
		gaf="results/alignment/{sample_id}/{reads_file}.gaf.zst"
	log:
		"logs/{sample_id}/parse_gaf.{reads_file}.log"
	shell:
		"""
		python3 {input.script} {input.gaf} > {output.file} 2> {log}
		"""

rule concatenate_files:
	output:
		combined = "results/alignment/{sample_id}/alignments-combined.processed.gaf"
	input:
		gaf_files = lambda wildcards: expand("results/alignment/{sample_id}/{reads_file}.processed.gaf", 
											sample_id=wildcards.sample_id,
											reads_file=get_sequences(wildcards.sample_id))
	shell:
		"""
		cat {input.gaf_files} > {output.combined}
		"""