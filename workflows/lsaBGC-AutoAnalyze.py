#!/usr/bin/env python

### Program: lsaBGC-AutoAnalyze.py
### Author: Rauf Salamzade
### Kalan Lab
### UW Madison, Department of Medical Microbiology and Immunology

# BSD 3-Clause License
#
# Copyright (c) 2021, Kalan-Lab
# All rights reserved.
#
# Redistribution and use in source and binary forms, with or without
# modification, are permitted provided that the following conditions are met:
#
# 1. Redistributions of source code must retain the above copyright notice, this
#	 list of conditions and the following disclaimer.
#
# 2. Redistributions in binary form must reproduce the above copyright notice,
#	 this list of conditions and the following disclaimer in the documentation
#	 and/or other materials provided with the distribution.
#
# 3. Neither the name of the copyright holder nor the names of its
#	 contributors may be used to endorse or promote products derived from
#	 this software without specific prior written permission.
#
# THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
# AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
# IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
# DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE
# FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
# DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
# SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
# CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY,
# OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
# OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

import os
import sys
import xlsxwriter
from time import sleep
from operator import itemgetter
import argparse
from collections import defaultdict
from Bio import SeqIO
from lsaBGC import util
import pandas as pd
from ete3 import Tree
import warnings
warnings.filterwarnings('ignore')

lsaBGC_main_directory = '/'.join(os.path.realpath(__file__).split('/')[:-2])
RSCRIPT_FOR_NJTREECONSTRUCTION = lsaBGC_main_directory + '/lsaBGC/Rscripts/createNJTree.R'
RSCRIPT_FOR_DEFINECLADES_FROM_PHYLO = lsaBGC_main_directory + '/lsaBGC/Rscripts/defineCladesFromPhylo.R'
RSCRIPT_FOR_BIGPICTUREHEATMAP = lsaBGC_main_directory + '/lsaBGC/Rscripts/plotBigPictureHeatmap.R'
RSCRIPT_FOR_BIGPICTUREPHYLO = lsaBGC_main_directory + '/lsaBGC/Rscripts/plotBigPicturePhyloWithLabels.R'
RSCRIPT_FOR_GCFGENEPLOTS = lsaBGC_main_directory + '/lsaBGC/Rscripts/gcfGenePlots.R'
RSCRIPT_FOR_DIVERGENCEPLOT = lsaBGC_main_directory + '/lsaBGC/Rscripts/divergencePlot.R'
RSCRIPT_FOR_POPULATIONS_ON_PHYLO = lsaBGC_main_directory + '/lsaBGC/Rscripts/GeneRatePhylogeny.R'

def create_parser():
	""" Parse arguments """
	parser = argparse.ArgumentParser(description="""
	Program: lsaBGC-AutoAnalyze.py
	Author: Rauf Salamzade
	Affiliation: Kalan Lab, UW Madison, Department of Medical Microbiology and Immunology

	Wrapper program to automate running lsaBGC analytical programs for each GCF. 
	
	Iteratively runs lsaBGC-See.py, lsaBGC-PopGene.py, lsaBGC-Divergence.py, lsaBGC-MIBiGMapper, lsaBGC-ComprehenSeeIve, 
	and optionally lsaBGC-DiscoVary.py for each GCF in a GCF listings directory, produced by lsaBGC-Ready, 
	lsaBGC-Cluster, or lsaBGC-AutoExpansion.py.
	""", formatter_class=argparse.RawTextHelpFormatter)

	parser.add_argument('-i', '--input_listing', help="Path to tab delimited file listing: (1) sample name\n(2) path to whole-genome Genbank and (3) path to whole-genome predicted proteome\n(an output of lsaBGC-Ready.py or lsaBGC-AutoExpansion.py).", required=True)
	parser.add_argument('-g', '--gcf_listing_dir', help='Directory with GCF listing files.', required=True)
	parser.add_argument('-m', '--orthofinder_matrix', help="OrthoFinder homolog group by sample matrix.", required=True)
	parser.add_argument('-o', '--output_directory', help="Parent output/workspace directory.", required=True)
	parser.add_argument('-k', '--sample_set', help="Sample set to keep in analysis. Should be file with one sample\nid per line.", required=False, default=None)
	parser.add_argument('-s', '--species_phylogeny', help="Path to species phylogeny in Newick format.", required=True)
	parser.add_argument('-w', '--expected_similarities', help="Path to file listing expected similarities between genomes/samples. This is\ncomputed most easily by running lsaBGC-Ready.py with '-t' specified, which will estimate\nsample to sample similarities based on alignment used to create species phylogeny.", required=True)
	parser.add_argument('-p', '--bgc_prediction_software', help='Software used to predict BGCs (Options: antiSMASH, DeepBGC, GECCO)\n[Default is antiSMASH].', default='antiSMASH', required=False)
	parser.add_argument('-u', '--populations', help='Path to user defined populations/groupings file. Tab delimited with 2 columns: (1) sample name and (2) group identifier.', required=False, default=None)
	parser.add_argument('-l', '--discovary_input_listing', help="Sequencing readsets for DiscoVary analysis. Tab delimited file listing:\n(1) sample name, (2) forward readset, (3) reverse readset for metagenomic/isolate\nsequencing data.", required=False, default=None)
	parser.add_argument('-n', '--discovary_analysis_name', help="Identifier/name for DiscoVary. Not providing this parameter will avoid\nrunning lsaBGC-DiscoVary step.", required=False, default=None)
	parser.add_argument('-mb', '--run_mibig_mapper', action='store_true', help="Run MIBiG mapping analysis.", default=False, required=False)
	parser.add_argument('-ogm', '--og_orthofinder_matrix', help="The original OrthoFinder homolog group by sample matrix - prior to possible expansion.", required=False, default=None)
	parser.add_argument('-c', '--cpus', type=int, help="Total number of CPUs to use [Default is 1].", required=False, default=1)

	args = parser.parse_args()
	return args

def lsaBGC_AutoAnalyze():
	"""
	Void function which runs primary workflow for program.
	"""

	"""
	PARSE REQUIRED INPUTS
	"""
	myargs = create_parser()

	outdir = os.path.abspath(myargs.output_directory) + '/'
	gcf_listing_dir = os.path.abspath(myargs.gcf_listing_dir) + '/'
	orthofinder_matrix_file = os.path.abspath(myargs.orthofinder_matrix)
	input_listing_file = os.path.abspath(myargs.input_listing)

	try:
		assert(os.path.isdir(gcf_listing_dir) and os.path.isfile(orthofinder_matrix_file) and os.path.isfile(input_listing_file))
	except:
		raise RuntimeError('Input directory with GCF listings does not exist, sample annotation file, or the OrthoFinder matrix does not exist. Exiting now ...')

	all_samples = set([])
	try:
		with open(input_listing_file) as oilf:
			for line in oilf:
				line = line.strip()
				sample, sample_gbk, sample_faa = line.split('\t')
				assert(util.is_genbank(sample_gbk))
				assert(util.is_fasta(sample_faa))
				all_samples.add(line.split('\t')[0])
	except:
		raise RuntimeError("Issue with validating input listing file with sample genome-wide genbanks and predicted proteomes is in correct format.")

	try:
		gcf_listings = 0
		for f in os.listdir(gcf_listing_dir):
			if f.startswith('GCF_') and f.endswith('.txt'):
				with open(gcf_listing_dir + f) as ogf:
					for line in ogf:
						line = line.strip()
						samp, bgc_path = line.split('\t')
						assert(samp in all_samples)
						assert(util.is_genbank(bgc_path))
				gcf_listings += 1
		assert(gcf_listings > 0)
	except:
		raise RuntimeError("Issue with validating at least single GCF listing file in the GCF listings directory.")

	try:
		with open(orthofinder_matrix_file) as omf:
			for i, line in enumerate(omf):
				line = line.strip('\n')
				ls = line.split('\t')
				if i == 0:
					for samp in ls[1:]:
						if samp != '':
							assert(samp in all_samples)
				else:
					assert(ls[0].startswith("OG") or ls[0].startswith("HOG") or ls[0].startswith('ASOF'))
	except:
		raise RuntimeError("Issue with validating OrthoFinder matrix is in correct format.")


	"""
	PARSE OPTIONAL INPUTS
	"""

	sample_set_file = myargs.sample_set
	bgc_prediction_software = myargs.bgc_prediction_software.upper()
	species_phylogeny_file = myargs.species_phylogeny
	expected_distances = myargs.expected_similarities
	population_listing_file = myargs.populations
	discovary_analysis_id = myargs.discovary_analysis_name
	discovary_input_listing = myargs.discovary_input_listing
	run_mibig_mapper = myargs.run_mibig_mapper
	original_orthofinder_matrix_file = myargs.og_orthofinder_matrix
	cpus = myargs.cpus

	if original_orthofinder_matrix_file != None:
		try:
			with open(original_orthofinder_matrix_file) as omf:
				for i, line in enumerate(omf):
					line = line.strip('\n')
					ls = line.split('\t')
					if i == 0:
						for samp in ls[1:]:
							if samp != '':
								assert (samp in all_samples)
					else:
						assert (ls[0].startswith("OG") or ls[0].startswith("HOG") or ls[0].startswith('ASOF'))
		except:
			raise RuntimeError("Issue with validating the original OrthoFinder matrix is in correct format.")

	try:
		assert (bgc_prediction_software in set(['ANTISMASH', 'DEEPBGC', 'GECCO']))
	except:
		raise RuntimeError('BGC prediction software option is not a valid option.')

	if species_phylogeny_file != None:
		try:
			assert(util.is_newick(species_phylogeny_file))
		except:
			raise RuntimeError('Species phylogeny provided either does not exist or is not in the proper format. Exiting now ...')

	if expected_distances != None:
		try:
			assert(os.path.isfile(expected_distances))
			with open(expected_distances) as ogdf:
				for line in ogdf:
					line = line.strip()
					sample_1, sample_2, gen_est = line.split('\t')
		except:
			raise RuntimeError('GenomeWide estimates file provided does not exist or does not meet expected formatting. Exiting now ...')

	if population_listing_file != None:
		try:
			with open(population_listing_file) as oplf:
				for line in oplf:
					line = line.strip()
					sample, pop = line.split('\t')
		except:
			raise RuntimeError('Population listings file provided does meet expected formatting.')

	if discovary_input_listing != None:
		try:
			with open(discovary_input_listing) as odilf:
				for line in odilf:
					line = line.strip()
					sample, frw_pe_file, rev_pe_file = line.split('\t')
					assert(util.is_fastq(frw_pe_file))
					assert(util.is_fastq(rev_pe_file))
					assert(sample in all_samples)
		except:
			raise RuntimeError('DiscoVary paired-end sequencing data listings file does not meet expected formatting.')

	"""
	START WORKFLOW
	"""

	if os.path.isdir(outdir):
		sys.stderr.write("Output directory exists. Continuing in 5 seconds ...\n ")
		sleep(5)
	else:
		os.system('mkdir %s' % outdir)

	# create logging object
	log_file = outdir + 'Progress.log'
	logObject = util.createLoggerObject(log_file)
	version_string = util.parseVersionFromSetupPy()
	logObject.info('Running version %s' % version_string)

	# Step 0: Log input arguments and update reference and query FASTA files.
	logObject.info("Saving parameters for easier determination of results basis in the future.")
	parameters_file = outdir + 'Parameter_Inputs.txt'
	parameter_values = [gcf_listing_dir, input_listing_file, orthofinder_matrix_file, outdir,
						species_phylogeny_file, expected_distances, population_listing_file,
						discovary_analysis_id, discovary_input_listing, bgc_prediction_software,
						sample_set_file, run_mibig_mapper, original_orthofinder_matrix_file, cpus]
	parameter_names = ["GCF Listings Directory", "Listing File of Sample Annotation Files for Initial Set of Samples",
					   "OrthoFinder Homolog Matrix", "Output Directory", "Species Phylogeny File in Newick Format",
					   "File with Expected Sample to Sample Amino Acid Distance Estimations",
					   "Clade/Population Listings File", "DiscoVary Analysis ID",
					   "DiscoVary Sequencing Data Location Specification File", "BGC Prediction Software",
					   "Sample Retention Set", "Run MIBiG Mapping Analysis?", "Original OrthoFinder Homolog Matrix",
					   "CPUs"]
	util.logParametersToFile(parameters_file, parameter_names, parameter_values)
	logObject.info("Done saving parameters!")

	# Step 0: (Optional) Parse sample set retention specifications file, if provided by the user.
	sample_retention_set = util.getSampleRetentionSet(sample_set_file)

	if sample_retention_set != None:
		# Editing GCF listing files and input listing file to keep only samples of interest
		update_input_listing_file = outdir + 'Sample_Annotation_Files.Pruned.txt'
		update_input_listing_handle = open(update_input_listing_file, 'w')
		with open(input_listing_file) as oilf:
			for line in oilf:
				line = line.strip()
				ls = line.split('\t')
				if ls[0] in sample_retention_set:
					update_input_listing_handle.write(line + '\n')
		update_input_listing_handle.close()

		update_gcf_listing_dir = outdir + 'GCF_Listings_Pruned/'
		if not os.path.isdir(update_gcf_listing_dir):
			os.system('mkdir %s' % update_gcf_listing_dir)

		if species_phylogeny_file:
			tree = Tree(species_phylogeny_file)
			tree.prune(list(sample_retention_set))
			pruned_species_phylogeny_file = outdir + 'Species_Phylogeny.pruned.tre'
			tree.write(format=1, outfile=pruned_species_phylogeny_file)
			species_phylogeny_file = pruned_species_phylogeny_file

		for g in os.listdir(gcf_listing_dir):
			update_gcf_listing_file = update_gcf_listing_dir + g
			update_gcf_listing_handle = open(update_gcf_listing_file, 'w')
			has_at_least_one_core_BGC_flag = False
			with open(gcf_listing_dir + g) as ogf:
				for line in ogf:
					line = line.strip()
					sample, bgc_path = line.split('\t')
					if sample in sample_retention_set:
						update_gcf_listing_handle.write(line + '\n')
						if not '_Expansion_BGC' in bgc_path.split('/')[-1]:
							has_at_least_one_core_BGC_flag = True
			update_gcf_listing_handle.close()
			if not has_at_least_one_core_BGC_flag:
				os.system('rm -f %s' % update_gcf_listing_file)

		input_listing_file = update_input_listing_file
		gcf_listing_dir = update_gcf_listing_dir

		if expected_distances != None:
			update_expected_distances_file = outdir + 'Expected_Similarities_Estimates.Pruned.txt'
			update_expected_distances_handle = open(update_expected_distances_file, 'w')
			with open(expected_distances) as ogdf:
				for line in ogdf:
					line = line.strip()
					sample_1, sample_2, gw_est = line.split('\t')
					if sample_1 in sample_retention_set and sample_2 in sample_retention_set:
						update_expected_distances_handle.write(line + '\n')
			update_expected_distances_handle.close()
			expected_distances = update_expected_distances_file

		if population_listing_file:
			updated_population_listing_file = outdir + 'Population_Mapping.Pruned.txt'
			updated_population_listing_handle = open(updated_population_listing_file, 'w')
			with open(population_listing_file) as oplf:
				for line in oplf:
					line = line.strip()
					if line.split('\t')[0] in sample_retention_set:
						updated_population_listing_handle.write(line + '\n')
			updated_population_listing_handle.close()
			population_listing_file = updated_population_listing_file

	pop_size = defaultdict(int)
	if population_listing_file:
		with open(population_listing_file) as oplf:
			for line in oplf:
				line = line.strip()
				samp, pop = line.split('\t')
				pop_size[pop] += 1

	see_outdir = outdir + 'See/'
	csee_outdir = outdir + 'ComprehenSeeIve/'
	pop_outdir = outdir + 'PopGene/'
	div_outdir = outdir + 'Divergence/'
	mbmap_outdir = outdir + 'MIBiG_Mapping/'

	if original_orthofinder_matrix_file != None:
		if not os.path.isdir(csee_outdir): os.system('mkdir %s' % csee_outdir)
	if not os.path.isdir(see_outdir): os.system('mkdir %s' % see_outdir)
	if not os.path.isdir(pop_outdir): os.system('mkdir %s' % pop_outdir)
	if not os.path.isdir(div_outdir): os.system('mkdir %s' % div_outdir)

	if discovary_analysis_id and discovary_input_listing:
		dis_outdir = outdir + 'DiscoVary_' + '_'.join(discovary_analysis_id.split()) + '/'
		if not os.path.isdir(dis_outdir): os.system('mkdir %s' % dis_outdir)

	if run_mibig_mapper:
		if not os.path.isdir(mbmap_outdir): os.system('mkdir %s' % mbmap_outdir)

	for g in os.listdir(gcf_listing_dir):
		gcf_id = g.split('.txt')[0]
		gcf_listing_file = gcf_listing_dir + g

		gcf_samples = set([])
		with open(gcf_listing_file) as oglf:
			for line in oglf:
				line = line.strip()
				sample, bgc_gbk = line.split('\t')
				gcf_samples.add(sample)

		logObject.info("Beginning analysis for GCF %s" % gcf_id)
		sys.stderr.write("Beginning analysis for GCF %s\n" % gcf_id)

		# 1. Run lsaBGC-See.py
		gcf_see_outdir = see_outdir + gcf_id + '/'
		lsabgc_see_checkpoint = gcf_see_outdir + 'CHECKPOINT.txt'
		if not os.path.isfile(lsabgc_see_checkpoint):
			os.system('rm -rf %s' % gcf_see_outdir)
			cmd = ['lsaBGC-See.py', '-g', gcf_listing_file, '-m', orthofinder_matrix_file, '-o', gcf_see_outdir,
				   '-i', gcf_id, '-s', species_phylogeny_file, '-p', bgc_prediction_software, '-c', str(cpus)]
			try:
				#print(' '.join(cmd))
				util.run_cmd(cmd, logObject)
				assert(os.path.isfile(lsabgc_see_checkpoint))
			except Exception as e:
				logObject.warning("lsaBGC-See.py was unsuccessful for GCF %s" % gcf_id)
				sys.stderr.write("Warning: lsaBGC-See.py was unsuccessful for GCF %s\n" % gcf_id)

		# 2. Run lsaBGC-ComprehenSeeIve.py
		if original_orthofinder_matrix_file != None:
			gcf_csee_outdir = csee_outdir + gcf_id + '/'
			lsabgc_csee_checkpoint = gcf_csee_outdir + 'CHECKPOINT.txt'
			if not os.path.isfile(lsabgc_csee_checkpoint):
				os.system('rm -rf %s' % gcf_csee_outdir)
				cmd = ['lsaBGC-ComprehenSeeIve.py', '-g', gcf_listing_file, '-m', original_orthofinder_matrix_file, '-o',
					   gcf_csee_outdir, '-i', gcf_id, '-s', species_phylogeny_file, '-p', bgc_prediction_software, '-c',
					   str(cpus)]
				try:
					#print(' '.join(cmd))
					util.run_cmd(cmd, logObject)
					assert(os.path.isfile(lsabgc_csee_checkpoint))
				except Exception as e:
					logObject.warning("lsaBGC-ComprehenSeeIve.py was unsuccessful for GCF %s" % gcf_id)
					sys.stderr.write("Warning: lsaBGC-ComprehenSeeIve.py was unsuccessful for GCF %s\n" % gcf_id)

		# 3. Run lsaBGC-PopGene.py
		gcf_pop_outdir = pop_outdir + gcf_id + '/'
		lsabgc_popgene_checkpoint = gcf_pop_outdir + 'CHECKPOINT.txt'
		if not os.path.isfile(lsabgc_popgene_checkpoint):
			os.system('rm -rf %s' % gcf_pop_outdir)
			cmd = ['lsaBGC-PopGene.py', '-g', gcf_listing_file, '-m', orthofinder_matrix_file, '-o', gcf_pop_outdir,
				   '-i', gcf_id, '-p', bgc_prediction_software, '-c', str(cpus)]
			if expected_distances != None:
				cmd += ['-w', expected_distances]
			if population_listing_file != None:
				cmd += ['-u', population_listing_file]
			try:
				#print(' '.join(cmd))
				util.run_cmd(cmd, logObject, stderr=sys.stderr, stdout=sys.stdout)
				assert(os.path.isfile(lsabgc_popgene_checkpoint))
			except Exception as e:
				logObject.warning("lsaBGC-PopGene.py was unsuccessful for GCF %s" % gcf_id)
				sys.stderr.write("Warning: lsaBGC-PopGene.py was unsuccessful for GCF %s\n" % gcf_id)

		# 4. Run lsaBGC-Divergence.py
		gcf_div_outdir = div_outdir + gcf_id + '/'
		lsabgc_divergence_checkpoint = gcf_div_outdir + 'CHECKPOINT.txt'
		if (not os.path.isfile(lsabgc_divergence_checkpoint)) and expected_distances and len(gcf_samples) > 1:
			os.system('rm -rf %s' % gcf_div_outdir)
			cmd = ['lsaBGC-Divergence.py', '-g', gcf_listing_file, '-l', input_listing_file, '-o', gcf_div_outdir,
				   '-i', gcf_id, '-a',	gcf_pop_outdir + 'Codon_Alignments_Listings.txt', '-c', str(cpus),'-w',
				   expected_distances]
			try:
				#print(' '.join(cmd))
				util.run_cmd(cmd, logObject)
				assert(os.path.isfile(lsabgc_divergence_checkpoint))
			except Exception as e:
				logObject.warning("lsaBGC-Divergence.py was unsuccessful for GCF %s" % gcf_id)
				sys.stderr.write("Warning: lsaBGC-Divergence.py was unsuccessful for GCF %s\n" % gcf_id)

		# 5. Run lsaBGC-MIBiGMapper.py
		gcf_mbm_outdir = mbmap_outdir + gcf_id + '/'
		lsabgc_mibigmap_checkpoint = gcf_mbm_outdir + 'CHECKPOINT.txt'
		if not os.path.isfile(lsabgc_mibigmap_checkpoint) and run_mibig_mapper:
			os.system('rm -rf %s' % gcf_mbm_outdir)
			cmd = ['lsaBGC-MIBiGMapper.py', '-g', gcf_listing_file, '-m', orthofinder_matrix_file, '-o', gcf_mbm_outdir,
				   '-i', gcf_id, '-p', bgc_prediction_software, '-c', str(cpus)]
			try:
				#print(' '.join(cmd))
				util.run_cmd(cmd, logObject)
				assert(os.path.isfile(lsabgc_mibigmap_checkpoint))
			except Exception as e:
				logObject.warning("lsaBGC-MIBiGMapper.py was unsuccessful for GCF %s" % gcf_id)
				sys.stderr.write("Warning: lsaBGC-MIBiGMapper.py was unsuccessful for GCF %s\n" % gcf_id)

		# 6. Run lsaBGC-DiscoVary.py
		if discovary_analysis_id and discovary_input_listing:
			gcf_dis_outdir = dis_outdir + gcf_id + '/'
			lsabgc_discovary_checkpoint = gcf_dis_outdir + 'CHECKPOINT.txt'
			if not os.path.isfile(lsabgc_discovary_checkpoint):
				os.system('rm -rf %s' % gcf_dis_outdir)
				cmd = ['lsaBGC-DiscoVary.py', '-g', gcf_listing_file, '-m', orthofinder_matrix_file, '-o',
					   gcf_dis_outdir, '-i', gcf_id, '-c', str(cpus), '-s', discovary_input_listing, '-p', bgc_prediction_software, '-a',
					   gcf_pop_outdir + 'Codon_Alignments_Listings.txt', '-l', input_listing_file]
				try:
					util.run_cmd(cmd, logObject, stderr=sys.stderr, stdout=sys.stdout)
					assert (os.path.isfile(lsabgc_discovary_checkpoint))
				except Exception as e:
					logObject.warning("lsaBGC-DiscoVary.py was unsuccessful for GCF %s" % gcf_id)
					sys.stderr.write("Warning: lsaBGC-DiscoVary.py was unsuccessful for GCF %s\n" % gcf_id)


	combined_tajimd_plot_input_file = outdir + 'Tajimas_D_Plotting_Input.txt'
	combined_betard_plot_input_file = outdir + 'Beta-RD_Plotting_Input.txt'
	combined_conser_plot_input_file = outdir + 'HG_Conservation_Plotting_Input.txt'
	combined_pmcopy_plot_input_file = outdir + 'HG_Proportion_MultiCopy_Plotting_Input.txt'
	combined_consensus_similarity_file = outdir + 'GCF_Homolog_Group_Consensus_Sequence_Similarity.txt'
	combined_divergence_results_file = outdir + 'GCF_Divergences.txt'
	consolidated_popgene_report_file = outdir + 'GCF_Homolog_Group_Information.txt'
	consolidated_mibig_report_file = outdir + 'Consolidated_MIBiG_Report.txt'

	combined_tajimd_plot_input_handle = open(combined_tajimd_plot_input_file, 'w')
	combined_betard_plot_input_handle = open(combined_betard_plot_input_file, 'w')
	combined_pmcopy_plot_input_handle = open(combined_pmcopy_plot_input_file, 'w')
	combined_conser_plot_input_handle = open(combined_conser_plot_input_file, 'w')
	combined_consensus_similarity_handle = open(combined_consensus_similarity_file, 'w')
	combined_orthoresults_unrefined_handle = open(consolidated_popgene_report_file, 'w')
	combined_divergence_results_handle = open(combined_divergence_results_file, 'w')
	combined_mibig_handle = open(consolidated_mibig_report_file, 'w')

	if not run_mibig_mapper:
		combined_mibig_handle.write('Did not request running lsaBGC-MIBiGMapper to map GCFs/homolog grousp to MIBiG.\n')

	combined_tajimd_plot_input_handle.write('\t'.join(['GCF', 'HG', 'start', 'end', 'con_dir', 'proportion', 'core', 'Tajimas_D', 'Single_Copy_in_GCF']) + '\n')
	combined_betard_plot_input_handle.write('\t'.join(['GCF', 'HG', 'start', 'end', 'con_dir', 'proportion', 'core', 'Beta_RD', 'Single_Copy_in_GCF']) + '\n')
	combined_conser_plot_input_handle.write('\t'.join(['GCF', 'HG', 'order', 'core', 'population', 'count']) + '\n')
	combined_pmcopy_plot_input_handle.write('\t'.join(['GCF', 'HG', 'start', 'end', 'con_dir', 'proportion', 'core', 'Prop_Multi_Copy', 'Single_Copy_in_GCF']) + '\n')
	if sample_retention_set == None:
		sample_retention_set = all_samples

	gcf_hg_to_mibig_prot = defaultdict(set)
	hg_gcfs = defaultdict(set)
	likely_mge_hgs = set([])
	combined_consensus_similarity_handle.write('\t'.join(['GCF', 'GCF_Order', 'Homolog_Group', 'Homolog_Group_Order', 'label', 'Difference_to_Consensus_Sequence']) + '\n')
	pop_header_written = False
	div_header_written = False
	mib_header_written = False
	for g in os.listdir(gcf_listing_dir):
		gcf_id = g.split('.txt')[0]

		gcf_pop_outdir = pop_outdir + gcf_id + '/'
		gcf_div_outdir = div_outdir + gcf_id + '/'
		gcf_mib_outdir = mbmap_outdir + gcf_id + '/'

		gcf_pop_results_unrefined = gcf_pop_outdir + 'Homolog_Group_Information.txt'
		gcf_div_results = gcf_div_outdir + 'Relative_Divergence_Report.txt'
		gcf_mib_results = gcf_mib_outdir + 'GCF_to_MIBiG_Relations.txt'

		# headers are written once, from the first GCF which actually has the respective result file
		if os.path.isfile(gcf_pop_results_unrefined):
			writeToOpenHandle(gcf_pop_results_unrefined, combined_orthoresults_unrefined_handle, not pop_header_written)
			pop_header_written = True
		if os.path.isfile(gcf_div_results):
			writeToOpenHandle(gcf_div_results, combined_divergence_results_handle, not div_header_written)
			div_header_written = True

		if os.path.isfile(gcf_mib_results):
			with open(gcf_mib_results) as ogmr:
				for li, line in enumerate(ogmr):
					line = line.strip()
					if li == 0:
						if not mib_header_written:
							combined_mibig_handle.write(line + '\n')
							mib_header_written = True
						continue
					ls = line.split('\t')
					gcf_hg_to_mibig_prot[ls[0] + '|' + ls[2]].add(ls[3])
					combined_mibig_handle.write(line + '\n')

		# skip GCFs for which lsaBGC-PopGene did not complete successfully
		if not os.path.isfile(gcf_pop_results_unrefined): continue

		hg_data = {}
		hg_coord_info = []
		pop_info_available = False
		with open(gcf_pop_results_unrefined) as ogpru:
			for j, line in enumerate(ogpru):
				line = line.strip('\n')
				ls = line.split('\t')
				if j == 0:
					if ls[-2] == 'population_proportion_of_members_with_hg':
						pop_info_available = True
				elif ls[4] != 'NA':
					hg = ls[2]
					annot = ls[3]
					if 'transpos' in annot or 'integrase' in annot:
						likely_mge_hgs.add(hg)
					hg_gcfs[hg].add(gcf_id)
					con_ord = int(ls[4])
					con_dir = int(ls[5])
					med_len = float(ls[8])
					prop = ls[12]
					core = ls[9]
					prop_mc = ls[6]
					single_copy_in_gcf = True
					if ls[7] == 'False': single_copy_in_gcf = False
					count_data = {'total': int(ls[11])}
					tajimas_d = ls[14]
					beta_rd = ls[17]
					if pop_info_available:
						count_data = {}
						for pc in ls[-2].split('|'):
							pop, pop_freq = pc.split('=')
							pop_count = pop_size[pop]*float(pop_freq)
							count_data[pop] = pop_count
					hg_data[hg] = [prop, core, tajimas_d, beta_rd, single_copy_in_gcf, prop_mc, count_data]
					hg_coord_info.append([hg, con_ord, con_dir, med_len])

		previous_end = 1
		for tupls in sorted(hg_coord_info, key=itemgetter(1)):
			hg, con_ord, con_dir, med_len = tupls
			start = previous_end
			end = previous_end + int(med_len)
			prop, core, tajimas_d, beta_rd, single_copy_in_gcf, prop_mc, count_data = hg_data[hg]
			scig_lab = '"//"'
			if single_copy_in_gcf:
				scig_lab = '""'
			combined_tajimd_plot_input_handle.write('\t'.join([str(x) for x in [gcf_id, hg, start, end, con_dir, prop, core, tajimas_d, scig_lab]]) + '\n')
			combined_betard_plot_input_handle.write('\t'.join([str(x) for x in [gcf_id, hg, start, end, con_dir, prop, core, beta_rd, scig_lab]]) + '\n')
			combined_pmcopy_plot_input_handle.write('\t'.join([str(x) for x in [gcf_id, hg, start, end, con_dir, prop, core, prop_mc, scig_lab]]) + '\n')
			for p in count_data:
				combined_conser_plot_input_handle.write('\t'.join([str(x) for x in [gcf_id, hg, con_ord, core, p, count_data[p]]]) + '\n')
			previous_end = end + 1

		hg_ordering = defaultdict(lambda: 'NA')
		with open(gcf_pop_results_unrefined) as ogpru:
			for i, line in enumerate(ogpru):
				if i == 0: continue
				line = line.strip()
				ls = line.split('\t')
				hg_ordering[ls[2]] = ls[4]

		gcf_pop_stats_outdir = gcf_pop_outdir + 'Codon_PopGen_Analyses/'
		gcf_consensus_sim_plot_lines = []
		total_samples_accounted = set([])
		for f in os.listdir(gcf_pop_stats_outdir):
			if f.endswith("_sim_to_consensus.txt"):
				samps_accounted = set([])
				hg = None
				with open(gcf_pop_stats_outdir + f) as ogpso:
					for line in ogpso:
						line = line.strip()
						hg, samp, diff = line.split('\t')
						samps_accounted.add(samp)
						total_samples_accounted.add(samp)
						gcf_consensus_sim_plot_lines.append(gcf_id + '\t' + gcf_id.split('_')[1] + '\t' + hg + '\t' + hg_ordering[hg] + '\t' + samp + '\t' + str(diff))
				for samp in sample_retention_set:
					if not samp in samps_accounted:
						gcf_consensus_sim_plot_lines.append(gcf_id + '\t' + gcf_id.split('_')[1] + '\t' + hg + '\t' + hg_ordering[hg] + '\t' + samp + '\t' + "NA")

		if float(len(total_samples_accounted))/float(len(sample_retention_set)) >= 0.1:
			combined_consensus_similarity_handle.write('\n'.join(gcf_consensus_sim_plot_lines) + '\n')
	combined_tajimd_plot_input_handle.close()
	combined_betard_plot_input_handle.close()
	combined_pmcopy_plot_input_handle.close()
	combined_conser_plot_input_handle.close()
	combined_consensus_similarity_handle.close()
	combined_orthoresults_unrefined_handle.close()
	combined_divergence_results_handle.close()
	combined_mibig_handle.close()

	# Create Final R plots:

	# create big-picture heatmap of presence/sequence-similarity to consensus sequence of homolog groups from each gcf
	big_picture_heatmap_pdf_file = outdir + 'Consensus_Sequence_Similarity_of_Homolog_Groups.pdf'
	cmd = ['Rscript', RSCRIPT_FOR_BIGPICTUREHEATMAP, species_phylogeny_file, combined_consensus_similarity_file,
		   str(population_listing_file), big_picture_heatmap_pdf_file]
	try:
		util.run_cmd(cmd, logObject)
	except Exception as e:
		logObject.error("Had issues with creating big picture heatmap.")
		raise RuntimeError("Had issues with creating big picture heatmap.")

	# create big-picture phylo with labels
	big_picture_phylo_pdf_file = outdir + 'Phylogeny_with_Labels.pdf'
	cmd = ['Rscript', RSCRIPT_FOR_BIGPICTUREPHYLO, species_phylogeny_file, str(population_listing_file),
		   big_picture_phylo_pdf_file]
	try:
		util.run_cmd(cmd, logObject)
	except Exception as e:
		logObject.error("Had issues with creating big picture heatmap.")
		raise RuntimeError("Had issues with creating big picture heatmap.")

	# create gcf pop gen stats and conservation plots
	gcf_gene_views_pdf_file = outdir + 'GCF_Conservation_and_PopStats_Views.pdf'
	cmd = ['Rscript', RSCRIPT_FOR_GCFGENEPLOTS, combined_tajimd_plot_input_file, combined_betard_plot_input_file,
		   combined_pmcopy_plot_input_file, combined_conser_plot_input_file, gcf_gene_views_pdf_file]
	try:
		util.run_cmd(cmd, logObject)
	except Exception as e:
		logObject.error("Had issues with creating GCF gene conservation and population stats views.")
		raise RuntimeError("Had issues with creating GCF gene conservation and population stats views.")

	# create divergence plot
	gcf_divergence_pdf_file = outdir + 'GCF_Divergence.pdf'
	cmd = ['Rscript', RSCRIPT_FOR_DIVERGENCEPLOT, combined_divergence_results_file, gcf_divergence_pdf_file]
	try:
		util.run_cmd(cmd, logObject)
	except Exception as e:
		logObject.error("Had issues with creating GCF vs. genome-wide divergence plots.")
		raise RuntimeError("Had issues with creating GCF vs. genome-wide divergence plots.")

	hg_gcf_counts = defaultdict(int)
	for hg in hg_gcfs:
		hg_gcf_counts[hg] = len(hg_gcfs[hg])

	# create a list of HGs useful to follow up with in CORASON
	corason_reference_faa_file = outdir + 'CORASON_Queries.faa'
	corason_reference_faa_handle = open(corason_reference_faa_file, 'w')
	multi_gcf_hgs_file = outdir + 'Multi_HG_GCFS.txt'
	multi_gcf_hgs_handle = open(multi_gcf_hgs_file, 'w')
	multi_gcf_hgs_handle.write('\t'.join(['HG', 'Avoid Because Likely MGE?', 'GCF Count', 'GCFs']) + '\n')
	for hg in sorted(hg_gcf_counts.items(), key=itemgetter(1), reverse=True):
		if hg[1] > 1:
			likely_mge = False
			if hg[0] in likely_mge_hgs:
				likely_mge = True
			multi_gcf_hgs_handle.write(hg[0] + '\t' + str(likely_mge) + '\t' + str(hg[1]) + '\t' + ', '.join(sorted(hg_gcfs[hg[0]])) + '\n')
			first_gcf = sorted(hg_gcfs[hg[0]])[0]
			first_gcf_hg_prot_seq_file = outdir + 'PopGene/' + first_gcf + '/Protein_Sequences/' + hg[0] + '.faa'
			try:
				with open(first_gcf_hg_prot_seq_file) as ofghpsf:
					for i, rec in enumerate(SeqIO.parse(ofghpsf, 'fasta')):
						if i == 0:
							corason_reference_faa_handle.write('>' + rec.id + '\n' + str(rec.seq) + '\n')
			except:
				pass
	multi_gcf_hgs_handle.close()
	corason_reference_faa_handle.close()

	if not run_mibig_mapper: gcf_hg_to_mibig_prot = None
	
	# create Excel spreadsheet
	writer = pd.ExcelWriter(outdir + 'lsaBGC_Pan_Secondary_Metabolome_Overview.xlsx', engine='xlsxwriter')
	workbook = writer.book
	dd_sheet = workbook.add_worksheet('Data Dictionary')
	dd_sheet.write(0, 0, 'WARNING: some evolutionary statistics are experimental - evaluate with caution!!!')
	dd_sheet.write(1, 0, 'Data Dictionary describing columns of "Overview" spreadsheets can be found on lsaBGC\'s Wiki at:')
	dd_sheet.write(2, 0, 'https://github.com/Kalan-Lab/lsaBGC/wiki/10.-Population-Genetics-Analysis-of-Genes-Found-in-a-GCF#data-dictionary')
	sl_df = util.loadSamplesIntoPandaDataFrame(input_listing_file, pop_spec_file=population_listing_file)
	sl_df.to_excel(writer, sheet_name='Samples used in AutoAnalyze', index=False, na_rep="NA")
	scprf_df = util.loadCustomPopGeneTableInPandaDataFrame(consolidated_popgene_report_file, mibig_info=gcf_hg_to_mibig_prot)
	scprf_df.to_excel(writer, sheet_name='Overview - Simple', index=False, na_rep="NA")
	cprf_df = util.loadTableInPandaDataFrame(multi_gcf_hgs_file)
	cprf_df.to_excel(writer, sheet_name='Multi-GCF HGs', index=False, na_rep="NA")
	stg_df = util.loadSampleToGCFIntoPandaDataFrame(gcf_listing_dir)
	stg_df.to_excel(writer, sheet_name='GCF to Sample Listings', index=False, na_rep="NA")
	if run_mibig_mapper:
		mibig_df = util.loadTableInPandaDataFrame(consolidated_mibig_report_file)
		mibig_df.to_excel(writer, sheet_name='GCFs and HGs to MIBiG Mapping', index=False, na_rep="NA")
	cprf_df = util.loadTableInPandaDataFrame(consolidated_popgene_report_file, mibig_info=gcf_hg_to_mibig_prot)
	cprf_df.to_excel(writer, sheet_name='Overview - Full', index=False, na_rep="NA")

	# format overview simple sheet
	worksheet = writer.sheets['Overview - Simple']
	num_rows, num_cols = scprf_df.shape

	warn_format = workbook.add_format({'bg_color': '#bf241f', 'bold': True, 'font_color': '#FFFFFF'})
	core_format = workbook.add_format({'bg_color': '#606896', 'bold': True, 'font_color': '#FFFFFF'})
	na_format = workbook.add_format({'font_color': '#a6a6a6', 'bg_color': '#FFFFFF', 'italic': True})
	header_format = workbook.add_format({'bold': True, 'text_wrap': True, 'valign': 'top', 'fg_color': '#D7E4BC', 'border': 1})

	worksheet.conditional_format('A2:BA' + str(num_rows + 1), {'type': 'cell', 'criteria': '==', 'value': '"NA"', 'format': na_format})
	worksheet.conditional_format('A1:BA1', {'type': 'cell', 'criteria': '!=', 'value': 'NA', 'format': header_format})

	if run_mibig_mapper:
		# warn against non-single-copy in GCF context
		worksheet.conditional_format('I2:I' + str(num_rows + 1), {'type': 'cell', 'criteria': '==', 'value': '"False"', 'format': warn_format})

		# highlight 'key' homolog groups in detection process of BGC
		worksheet.conditional_format('K2:K' + str(num_rows + 1), {'type': 'cell', 'criteria': '==', 'value': '"True"', 'format': core_format})

		# prop gene-clusters with hg
		worksheet.conditional_format('N2:N' + str(num_rows + 1),
								 {'type': '2_color_scale', 'min_color': "#f7de99", 'max_color': "#c29006",
								  "min_value": 0.0, "max_value": 1.0, 'min_type': 'num', 'max_type': 'num'})
		# gene-lengths
		worksheet.conditional_format('J2:J' + str(num_rows + 1),
									 {'type': '2_color_scale', 'min_color': "#a3dee3", 'max_color': "#1ebcc9",
									  "min_value": 100, "max_value": 2500, 'min_type': 'num', 'max_type': 'num'})

		# taj-d
		worksheet.conditional_format('P2:P' + str(num_rows + 1),
									 {'type': '3_color_scale', 'min_color': "#f7a09c", "mid_color": "#e0e0e0",
									  'min_type': 'num', 'max_type': 'num', 'mid_type': 'num',
									  'max_color': "#87cefa", "min_value": -2.0, "mid_value": 0.0, "max_value": 2.0})

		# beta-rd
		worksheet.conditional_format('Q2:Q' + str(num_rows + 1),
									 {'type': '3_color_scale', 'min_color': "#fac087", "mid_color": "#e0e0e0",
									  'min_type': 'num', 'max_type': 'num', 'mid_type': 'num',
									  'max_color': "#9eb888", "min_value": 0.75, "mid_value": 1.0, "max_value": 1.25})

		# max beta-rd gc
		worksheet.conditional_format('R2:R' + str(num_rows + 1),
									 {'type': '3_color_scale', 'min_color': "#fac087", "mid_color": "#e0e0e0",
									  'min_type': 'num', 'max_type': 'num', 'mid_type': 'num',
									  'max_color': "#9eb888", "min_value": 0.75, "mid_value": 1.0, "max_value": 1.25})

	else:
		# warn against non-single-copy in GCF context
		worksheet.conditional_format('H2:H' + str(num_rows + 1), {'type': 'cell', 'criteria': '==', 'value': '"False"', 'format': warn_format})

		# highlight 'key' homolog groups in detection process of BGC
		worksheet.conditional_format('J2:J' + str(num_rows + 1), {'type': 'cell', 'criteria': '==', 'value': '"True"', 'format': core_format})

		# prop gene-clusters with hg
		worksheet.conditional_format('M2:M' + str(num_rows + 1),
								 {'type': '2_color_scale', 'min_color': "#f7de99", 'max_color': "#c29006",
								  "min_value": 0.0, "max_value": 1.0, 'min_type': 'num', 'max_type': 'num'})
		# gene-lengths
		worksheet.conditional_format('I2:I' + str(num_rows + 1),
									 {'type': '2_color_scale', 'min_color': "#a3dee3", 'max_color': "#1ebcc9",
									  "min_value": 100, "max_value": 2500, 'min_type': 'num', 'max_type': 'num'})

		# taj-d
		worksheet.conditional_format('O2:O' + str(num_rows + 1),
									 {'type': '3_color_scale', 'min_color': "#f7a09c", "mid_color": "#e0e0e0",
									  'min_type': 'num', 'max_type': 'num', 'mid_type': 'num',
									  'max_color': "#87cefa", "min_value": -2.0, "mid_value": 0.0, "max_value": 2.0})

		# beta-rd
		worksheet.conditional_format('P2:P' + str(num_rows + 1),
									 {'type': '3_color_scale', 'min_color': "#fac087", "mid_color": "#e0e0e0",
									  'min_type': 'num', 'max_type': 'num', 'mid_type': 'num',
									  'max_color': "#9eb888", "min_value": 0.75, "mid_value": 1.0, "max_value": 1.25})

		# max beta-rd gc
		worksheet.conditional_format('Q2:Q' + str(num_rows + 1),
									 {'type': '3_color_scale', 'min_color': "#fac087", "mid_color": "#e0e0e0",
									  'min_type': 'num', 'max_type': 'num', 'mid_type': 'num',
									  'max_color': "#9eb888", "min_value": 0.75, "mid_value": 1.0, "max_value": 1.25})

	workbook.close()

	# clean up final directory:
	final_results_dir = outdir + 'Final_Results/'
	inter_results_dir = outdir + 'Intermediate_Results/'
	util.setupReadyDirectory([final_results_dir, inter_results_dir])
	for fd in os.listdir(outdir):
		if os.path.isdir(fd): continue
		if fd.endswith('.pdf') or fd.endswith('.xlsx') or fd.endswith('.faa'): os.system('mv %s %s' % (outdir + fd, final_results_dir))
		elif fd.endswith('.txt'): os.system('mv %s %s' % (outdir + fd, inter_results_dir))

	final_results_see_dir = final_results_dir + 'GCFs_across_Species_Tree_Views_from_lsaBGC-See/'
	util.setupReadyDirectory([final_results_see_dir])
	lsabgc_see_outdir = outdir + 'See/'
	for gcf in os.listdir(lsabgc_see_outdir):
		see_species_pdf_result = lsabgc_see_outdir + gcf + '/BGC_Visualization.species_phylogeny.pdf'
		if os.path.isfile(see_species_pdf_result):
			new_name = final_results_see_dir + gcf + '.pdf'
			os.system('cp %s %s' % (see_species_pdf_result, new_name))

	if original_orthofinder_matrix_file != None:
		final_results_csee_dir = final_results_dir + 'GCFs_across_Species_Tree_Views_from_lsaBGC-ComprehenSeeIve/'
		util.setupReadyDirectory([final_results_csee_dir])
		lsabgc_csee_outdir = outdir + 'ComprehenSeeIve/'
		for gcf in os.listdir(lsabgc_csee_outdir):
			csee_species_pdf_result = lsabgc_csee_outdir + gcf + '/BGC_Visualization.species_phylogeny.pdf'
			if os.path.isfile(csee_species_pdf_result):
				new_name = final_results_csee_dir + gcf + '.pdf'
				os.system('cp %s %s' % (csee_species_pdf_result, new_name))

	# Close logging object and exit
	util.closeLoggerObject(logObject)
	sys.exit(0)

def writeToOpenHandle(gcf_results_file, combined_results_handle, include_header):
	with open(gcf_results_file) as ogrf:
		for i, line in enumerate(ogrf):
			if i == 0 and include_header:
				combined_results_handle.write(line)
			elif i != 0:
				combined_results_handle.write(line)

if __name__ == '__main__':
	lsaBGC_AutoAnalyze()
