# gene-fam-assign
Assign proteomes to gene families, using either hmmsearch or a sequence search against a sample of the sequences
from all gene families.

The code in this repository manages the assignment of gene sets (proteomes) to gene families, represented
either as hmmer hmm "databases" (compressed and indexed HMMs), or as a file of protein sequences from the 
gene families, with identifiers comprised of the gene family ID followed by the sequence ID, e.g. 
    >Legume.fam3.00001__singl.CAF01.gnm1.ann1.evm_model_Chr03_2437
    >Legume.fam3.00001__glyma.Wm82.gnm4.ann1.Glyma.06G281100.1
    >Legume.fam3.00001__tripr.MilvusB.gnm2.ann1.mRNA40501

The utility `bin/make_reduced_fam_sample.sh` creates a target file of protein sequences, given a directory
of protein seuqences from all gene families. The code was designed for the LIS, SoyBase, and PeanutBase 
projects, but should be applicable for any set of proteomes against either a suitably formatted protein 
sequence target or an HMM collection.

## Installation

The only required dependencies are the [hmmer package](http://hmmer.org), [mmseqs2](https://github.com/soedinglab/mmseqs2),
and bgzip (from htslib). Install these and put the executables on your path however you prefer. 

In the context of the legumeinfo/soybase/peanutbase project, the environment `ds-curate` suffices.

Alternatively, create a dedicated conda environment called `gene-fam-assign` from the environment.yml in this repository:

    conda env create

Then activate the conda environment (the command for environment activation may differ depending on the platform).
```
    conda activate gene-fam-assign
      #or
    source activate gene-fam-assign
```

## Preparing for a run by creating the HMM database (if not yet created)

If the `search_method` is "hmmsearch", then  "hmmpress"ed HMM target is required. 
In the context of the legumeinfo/soybase/peanutbase project, such a target is available at 
`/project/legume_project/common_data/genefamilies`, named as `legume.fam3.VLMQ`.
This target has the HMMs for all gene families in the "legume family3" set.

In other contexts (you have your own gene families and associated HMMs), you're on your own for generating
the "hmmpress"ed HMM target. Do this by concatenating the hmmer-format HMMs into a file, then running 
hmmpress on that file. Put the file into the data directory of this repository (or if in another 
location, indicate the path in the config directory).

If the `search_method` is "align_sample", then mmseqs2 will be used for the searching. 
In that case, provide a collection of family multi-fasta protein files representing 
all gene families, with defline formats like the following ...
    >Legume.fam3.00001__glyma.Wm82.gnm4.ann1.Glyma.06G281100.1

To create a sammple from the gene families to use as the target, use the utility `make_reduced_fam_sample.sh`.

## Running the program

Check the provided config file and make sure that either the `hmmdb` or the sampled gene family files are available.

The paths to the protein files for which you want to make gene family assignments should be provided in the `data` directory.

Alternatively, create a directory `work_directory/00_fasta` and place your uncompressed protein files in it.

Then call the driver script, `gfa.sh`, with at least the `-l data/lis.protein_files` and the `-c config/gfa.conf`
parameters (the list of filepaths to the list of compressed fast files to use as queries, and the config file).
The (gzipped) fasta files should be local to your filesystem.

It is presumed that the work will be done on a HPC resource, called via a slurm or comparable job submission script. 
See the example: `batch_gfa.sh`

The job script accomplishes three things (apart from requesting system resources):
 - Loads the dependencies -- comprised of the hmmer package (the example script uses conda)
 - Adds scripts (in bin/) to the PATH
 - Calls the driver script, e.g. `gfa.sh -l data/lis.protein_files -c config/gfa.conf`

Call the batch script like so (assuming slurm and the batch script by this name):
```
  sbatch batch_gfa.sh
```

## Optimizing the search speed

The greatest search speed will be achieved with a relatively large number of fasta query files and
a comparable number of threads. The hmmsearch `--cpu` parameter can also be set, but as hmmsearch
is highly IO-bound, increasing this parameter beyond 1 or 2 doesn't give net improvements in speed.
In fact, in our tests, we found no increase in speed for --cpu 2 over --cpu 1. Nevertheless, 
trusting the hmmer documentation, we recommend using `--cpu 2` (as set in the example config file), 
unless the number of data sets to be analyzed is greater than 2xNPROC; in that case, set --cpu 1.

Example: if you have 20 annotation sets to use as queries against the HMMdb, then leave `--cpu 2`
and make sure that `#SBATCH --ntasks-per-node=40` (or higher), to ensure that 20 searches run in parallel.

