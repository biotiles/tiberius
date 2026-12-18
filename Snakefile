import glob
import os
from pathlib import Path


nbatches = 20

rule tiberius:
	input: "data/assemblies/{species}.fasta"
	output: 
		gtf = "results/{species}/{species}-predictions.gtf",
		proteins = "results/{species}/{species}-proteins.fasta",
		transcripts = "results/{species}/{species}-transcripts.fasta"
	container: "docker://reslp/tiberius:2.0.5"
	threads: 20
	shell:
		"""
		tiberius.py --genome {input} --model_cfg fungi.yaml --threads {threads} --out {output.gtf} --protseq {output.proteins} --codingseq {output.transcripts}
		"""	
rule split_proteins:
	input:
		rules.tiberius.output.proteins
	output:
		dir = directory("results/{species}/INTERPROSCAN/protein_batches"),
		checkpoint = "results/{species}/INTERPROSCAN/split_proteins.ok",
	singularity:
		"docker://reslp/biopython_plus:1.77"
	params:
		n_batches = nbatches,
		wd = os.getcwd(),
	shell:
		"""
		mkdir {output.dir}
		cd {output.dir}

		{params.wd}/bin/split_fasta.py {params.wd}/{input} {params.n_batches}

		touch {params.wd}/{output.checkpoint}
		"""

rule interproscan:
	input:
		checkpoint = rules.split_proteins.output,
	params:
		folder="{species}",
		wd = os.getcwd(),
		protein_batch_file = "results/{species}/INTERPROSCAN/protein_batches/{batch}.fasta"
	singularity:
		"docker://reslp/interproscan-wrapper:5.77-108.0"
	log:
		"results/{species}/logs/ipscan.{batch}.log"
	output:
		check = "results/{species}/INTERPROSCAN/iprscan.{batch}.done",
		outxml = "results/{species}/INTERPROSCAN/output_xmls/{batch}.xml"
	threads: 10
	shell:
		"""
		# this now expects that data/external/interproscan exists
		data/external/interproscan/interproscan.sh -cpu {threads} -i {params.protein_batch_file} -o {output.outxml} -f XML -goterms -pa 2>&1 | tee {log}
		touch {output.check}
		"""

# this should be moved to utilities or functions.smk:
def get_iprbatches(wildcards):
	file_list = []
	for batch in range(1,nbatches+1):
		file_list.append("results/" + wildcards.species + "/INTERPROSCAN/output_xmls/" + "%04d.xml" % batch)
	return file_list


rule gather_iprscan:
	input:
		get_iprbatches
	output:
		"results/{species}/INTERPROSCAN/aggregate_INTERPROSCAN.done"
	singularity:
		"docker://reslp/interproscan-wrapper:5.77-108.0"
	shell:
		"""
		head -n 1 {input[0]} > results/{wildcards.species}/INTERPROSCAN/iprscan.xml
		for f in $(echo "{input}"); do cat $f | tail -n +2 | head -n -1; done >> results/{wildcards.species}/INTERPROSCAN/iprscan.xml
		tail -n 1 {input[0]} >> results/{wildcards.species}/INTERPROSCAN/iprscan.xml

		for f in $(echo "{input}"); do echo $f; data/external/interproscan/interproscan.sh -m convert -i $f -o results/{wildcards.species}/INTERPROSCAN/output_xmls/$(basename "$f" .xml).tsv -f TSV; done
		cat results/{wildcards.species}/INTERPROSCAN/output_xmls/*.tsv > results/{wildcards.species}/INTERPROSCAN/{wildcards.species}_interproscan.tsv
		touch {output}
		"""

rule reformat_annotations:
	input:
		iprdone = rules.gather_iprscan.output,
		gtf = rules.tiberius.output.gtf
	output:
		gff3 = "results/{species}/INTERPROSCAN/{species}-annotations.gff3",
		tsv = "results/{species}/INTERPROSCAN/{species}-annotations.tsv"
	params:
		xml = "results/{species}/INTERPROSCAN/iprscan.xml"
	shell:
		"""
		bin/transfer_functional_annotations.py -x {params.xml} -g {input.gtf} -o {output.gff3}
		bin/summarize_gff3_functional_annotations.py -i {output.gff3} -o {output.tsv} --feature-type gene
		"""

def get_species():
	#files = [os.path.basename(p) for p in glob.glob("data/assemblies/*.fasta")]
	files = [p.stem for p in Path("data/assemblies").glob("*.fasta")]
	#return "Cladonia_ochrochlora"
	return files

rule all:
	input: 
		expand("results/{species}/{species}-predictions.gtf", species=get_species()),
		expand("results/{species}/INTERPROSCAN/split_proteins.ok", species=get_species()),
		expand("results/{species}/INTERPROSCAN/aggregate_INTERPROSCAN.done", species=get_species()),
		expand("results/{species}/INTERPROSCAN/{species}-annotations.tsv", species=get_species())
