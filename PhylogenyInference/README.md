# Phylogeny inference with `PhyloBayes`

## Brief introduction

We have simulated a 12-taxon alignment consisting of 50 AA residues ([`prot_aln.phy`](00_inp_data/prot_aln.phy)) under a specific protein model (we shall reveal which one later! :smile: ).

At the end of the practical session, we shall have a general discussion based on the results we will go through guided by the following questions:

* What do you think about our inference results? Are the inferred parameter values close to those we used to simulate our dataset?
* If you were to carry out these analyses again, would you change anything? If so, which steps would you change and why?

But now, without further ado... Let's start our practical on Bayesian phylogeny inference with `PhyloBayes`!

## Formatting input data

The input sequence files read by `PhyloBayes` must have a PHYLIP format:

```text

<num_taxa> <num_characters>

sp_1 
sp_2

.
.
.

sp_n
```

> [!IMPORTANT]
>
>* Taxa labels (or tag identifiers) may have more than 10 characters (i.e., "relaxed" PHYLIP format), but it is recommended to keep it short.
>* At least one space between the tag identifier and the first character of the sequence string is required. In other words, if you put at least one space after the tag identifier, `PhyloBayes` will expect you to start the sequence after such a space!
>* The following characters will all be considered equivalent to missing data: `-`, `?`, `$`, `.`, `*`, `X`, `x`, as well as the degenerate bases of nucleic acid sequences (`B`, `D`, `H`, `K`, `M`, `N`, `R`, `S`, `V`, `W`, `Y`), and the `B` and `Z` characters for protein sequences.

Please note that, even though we have used a 12-taxon tree topology to simulate our alignment, we will not be using an initial tree for the tree search nor constrain a specific tree topology under which sampling would take place (i.e., we will not use options `-t` or `-T`, respectively). We will try to see whether we can recover the same phylogeny when running `PhyloBayes`. Nevertheless, if you were to use the aforementioned options when analysing your dataset, please bear in mind that the input tree file should be in **NEWICK format**. In addition, **the tag identifiers for the taxa present in your phylogeny must match those you have in your alignment (they are case sensitive!)**.

> [!IMPORTANT]
> If there are taxa that you included in your input tree file but you missed in your input sequence file, such taxa will be pruned from your tree topology. Nevertheless, if there are taxa present in the input sequence file but you did not include them in your input tree file, `PhyloBayes` will exit with an error message.

## The `CAT` model, exchangeability rates, and profile mixture

The **CAT (categories) model** was proposed by Lartillot and Philippe ([2004](http://www.atgc-montpellier.fr/download/papers/cat_2004.pdf)) with the aim to relax the assumption that the same substitution process is responsible for how the sites of a protein evolve. The main key points of this model are the following:

* The tendency of each nucleotide or residue to be in a specific site position in a molecular alignment depends on various biological processes (e.g., selective constraints). **Linking nucleotide or residue equilibrium frequencies** to the **substitution process** has shown to **reduce systematic errors** in phylogeny inference such as **long-branch attraction** problems, and it is **less prone to underestimate branch lengths**.

> [!NOTE]
> The `CAT` models implemented in `PhyloBayes` can account for among-site compositional heterogeneity when using both nucleotide and protein alignments.

* Each site in the alignment is assigned a **frequency vector profile** over the 20 AA residues or the 4 nucleotide bases (i.e., **frequencies differ between sites**, but several sites can share the same profile!). By **combining such vector profiles** (profile mixture) with a **single set of exchangeability rates**, we can derive **site-specific substitution processes**. It is noteworthy that the global exchangeability can be fixed to **uniform** values (e.g., `-poi`; each site then behaves like an F81 model with its own frequencies) or **empirical estimates** (e.g., `-lg`, `-wag`, `-jtt`, `-mtrev`, `-mtzoa`, `-mtart`) -- useful when analysing very large phylogenomic datasets to reduce computational time. Alternatively, they can also be **inferred from the data** (i.e., `-gtr`). Users can also implement their own custom set of exchangeability rates (i.e., `-rr <filename>`; exchangeability rates are fixed to the values given in `<filename>`)!

> [!IMPORTANT]
> Any set of **exchangeability rates** can be combined with any of the three types of **profile mixture** implemented in `PhyloBayes`, but the same set of exchangeabilities will be used by all components of the mixture:
>
>* A Dirichlet process is used to infer the frequency profiles across sites: `-cat`. Non-parametric **Dirichlet processes** (sometimes considered as a "distribution of distributions" or "infinite mixture models") are used to model the aforementioned **site-specific equilibrium frequency profiles**. Note that Dirichlet processes assume that there are an infinite number of clusters/categories to which each site can be assigned, but we do not know _a priori_ which category each site goes to. In phylogenetic inference, each site of the input sequence alignment will be given a **frequency vector profile** over the 20 AA residues (if protein data) or over the 4 nucleotide bases (if nucleotide data). Such a vector will then be used to calculate the probability of each residue/base being at each site, hence why this process can account for among-site compositional heterogeneity.
>* A mixture of $n$ components/categories is **fixed**, but weights and profiles are random variables: `-ncat <n>`. With `-ncat 1`, all sites share one profile estimated from the data. In other words, there will be one single profile shared by all sites.
>* A mixture of **pre-defined profiles** is used (weights are re-estimated). Empirical models (e.g., C20, C60, etc.) used have a fixed number of components estimated on a large database of MSAs: `-catfix <predef>`. Alternatively, users may have established their own empirical model after estimating its fixed components on their dataset/s: `-catfix <filename>`.
>
> Nevertheless, the same set of exchangeability rates will be used by all components of the mixture!

E.g.: If the GTR model, `-gtr`, was chosen to infer the global exchangeability rates from nucleotide data...

> **Exchangeability rates**:

$$\mathrm{R=}\left(\begin{array}{cccc}
. & a & b & c\\
a & . & d & e\\
b & d & . & f\\
c & e & f & .
\end{array}\right)$$

>> The exchangeability rates will be the same for all components of the profile mixture selected by the user. The example above shows an example under the GTR model (all exchangeability rates are free parameters), but other matrices are available and exchangeability rates will be fixed: `-poi`, `-lg`, `-wag`, `-jtt`, `-mtrev`, `-mtzoa`, `-mtart`, `-rr <filename>`.

> **Equilibrium frequencies**:

$\left[\pi_{T},\pi_{C},\pi_{A},\pi_{G}\right]$

>> The equilibrium frequencies vary across sites, the option you specify decides how such variation is modelled: `-cat`, `-ncat <n>`, `-catfix <predef>`, `-catfix <filename>`.

> **Rate matrix (GTR)**

$$\mathrm{Q^{(k)}=}\left(\begin{array}{cccc}
. & a\pi_{C}^{(k)} & b\pi_{A}^{(k)} & c\pi_{G}^{(k)}\\
a\pi_{T}^{(k)} & . & d\pi_{A}^{(k)} & e\pi_{G}^{(k)}\\
b\pi_{T}^{(k)} & d\pi_{C}^{(k)} & . & f\pi_{G}^{(k)}\\
c\pi_{T}^{(k)} & e\pi_{C}^{(k)} & f\pi_{A}^{(k)} & .
\end{array}\right)$$

If we try to put all the information above in one (very simplified!) image...

<p align="center">
 <img width="550" height="300" src="figs/fig1.jpg">
</p>

* Some of the models you could try to run in `PhyloBayes` are shown below:

<table>

<!-- HEADER -->
<tr>
<th>Profile mixture<br>(Equilibrium frequency profiles across sites)</th>
<th>Exchangeabilities<br>(Equal/Estimated/Empirical/User-defined)</th>
<th><code>PhyloBayes</code> option </th>
</tr>
<!-- FIRST ROW -->
<tr>
<td rowspan="4">Among-site compositional heterogeneity (CAT)</td><td>Poisson (all exchangeabilities equal; frequencies given by the profile option)</td><td><code>-cat -poisson</code></td>
</tr>
<tr>
<td>GTR (exchangeabilities estimated from the data)</td><td><code>-cat -gtr</code></td>
</tr>
<tr>
<td>LG, WAG, JTT, MTREV, MTZOA, MTART</td><td><code>-cat -lg</code>, <code>-cat -wag</code>, <code>-cat -jtt</code>, <code>-cat -mtzoa</code>, <code>-cat -mtart</code>, <code>-cat -mtrev</code></td>
</tr>
<tr>
<td>Own exchangeability rates</td><td><code>-cat -rr [user_filename]</code></td>
</tr>
<!-- SECOND ROW -->
<tr>
<td rowspan="4">Among-site compositional homogeneity</td><td>Poisson (all exchangeabilities equal; frequencies given by the profile option)</td><td><code>-ncat 1 -poisson</code></td>
</tr>
<tr>
<td>GTR (exchangeabilities estimated from the data)</td><td><code>-ncat 1 -gtr</code> OR <code>-gtr</code></td>
</tr>
<tr>
<td>LG, WAG, JTT, MTREV, MTZOA, MTART</td><td><code>-ncat 1 -lg</code>, <code>-ncat 1 -wag</code>, <code>-ncat 1 -jtt</code>, <code>-ncat 1 -mtzoa</code>, <code>-ncat 1 -mtart</code>, <code>-ncat 1 -mtrev</code></td>
</tr>
<tr>
<td>Own exchangeability rates</td><td><code>-ncat 1 -rr [user_filename]</code></td>
</tr>
<!-- THIRD ROW -->
<tr>
<td rowspan="4">Empirical mixture models (e.g., "CXX" [Quang et al., 2008], "WLSR5" [Wang et al., 2008], or user-defined empirical profiles) </td><td>Poisson (all exchangeabilities equal; frequencies given by the profile option)</td><td><code>-catfix c10 -poisson</code></td>
</tr>
<tr>
<td>GTR (exchangeabilities estimated from the data)</td><td><code>-catfix c60 -gtr</code></td>
</tr>
<tr>
<td>LG, WAG, JTT, MTREV, MTZOA, MTART</td><td>E.g.: <code>-catfix C10 -lg</code>, <code>-catfix C10 -wag</code>, <code>-catfix WLSR5 -jtt</code>, <code>-catfix C10 -mtzoa</code>, <code>-catfix C10 -mtart</code>, <code>-catfix C10 -mtrev</code></td>
</tr>
<tr>
<td>Own exchangeability rates</td><td><code>-catfix [user_filename_prof] -rr [user_filename_er]</code></td>
</tr>

</table>

## Running `PhyloBayes`

Once we have our simulated alignments ready, we can run `PhyloBayes` under different models that we believe our dataset may have been simulated under:!

> [!IMPORTANT]
> Analyses in `PhyloBayes` can take a long time to run, and so we have the results ready. Nevertheless, we will go through the assumptions and commands you would need to run in this case.

* `CAT+GTR`: **among-site compositional heterogeneity** is assumed. The exchangeability rates will be based on the **GTR substitution matrix** (`-gtr`) and a **Dirichlet process will be used to infer the frequency profiles across sites** (CAT model, `-cat`).
* `GTR`: **among-site compositional homogeneity** is assumed. The exchangeability rates will be based on the **GTR substitution matrix** (`-gtr`) and a **uniform density will be modelling frequency profiles across sites** (i.e., `-ncat 1`, one single matrix of profiles for all sites of the alignment).
* `CAT+LG`: **among-site compositional heterogeneity** is assumed. The exchangeability rates will be based on the **LG substitution matrix** (`-lg`) and a **Dirichlet process will be used to infer the frequency profiles across sites** (CAT model, `-cat`).
* `LG`: **among-site compositional homogeneity** is assumed. The exchangeability rates will be based on the **LG substitution matrix** (`-lg`) and a **uniform density will be modelling frequency profiles across sites** (i.e., `-ncat 1`, one single matrix of profiles for all sites of the alignment).

> [!IMPORTANT]
> Other commands that we will be using that we have not mentioned before:
>
> * `-s`: in `PhyloBayes` v4.9a, the "save all" mode is activated. In other words, both the tree topologies and all parameters sampled during the MCMC are saved. Nevertheless, when using the MPI version of `PhyloBayes` v1.9, this option does nothing.
> * `-d`: option used to specify the path to the input sequence file.
> * `-x`: the frequency with which the samples are saved can be specified, e.g., `-x 500` would save every 500 samples "forever" or until the chains are stopped. If a second number is included, however, one can also specify the number of samples that are to be collected so that the chains can stop. E.g., `-x 500 20000` would make `PhyloBayes` collect samples every 500 iterations until a total of 20,000 samples are saved, after which the chain would stop.

While yesterday you learnt how to use ML-based approaches to compare different evolutionary models, today you will learn how to use **cross-validation** to do so! Firstly, we will create our working environment so that we can have as many directories (folders) as models we are going to be testing:

```sh
# Run from `PhylogenyInference`
# If you are not already in this directory, please change directories
# until you are here

# Create our working directory to run `PhyloBayes`
mkdir 01_PhyloBayes
cd 01_PhyloBayes
for i in `seq 1 4`
do
mkdir -p {pb_catgtr,pb_gtr,pb_catlg,pb_lg}/$i
done
```

Just so that you get an idea of how to run `PhyloBayes`, we will just show you the command required to run one chain under one of these models and other commands to track the process number linked to that run you have just launched in the server. We will then kill that process and navigate through the output files you should have obtained in various errors!

```sh
# Run from `01_PhyloBayes`
# If you are not already in this directory, please change directories
# until you are here

# We will run one chain under the CAT+GTR model for protein data
cd pb_catgtr/1
pb -s -d ../../../00_inp_data/prot_aln.phy -cat -gtr -x 10 500 pb_catgtr_run1 &
# If you want to keep that PID number in a file, you can run
# the following code
pid=$!
echo Start job for chain 1 under and PI process $pid > log_pb_catgtr_chain1_PIDval.txt
```

> [!NOTE]
> As you can see, by typing the `&` at the end of the command that runs `PhyloBayes`, you can now keep using the terminal while the Bayesian program is running on the background!

These analyses are not as quick as those you ran yesterday under a ML-based approach -- they can take from hours to months (even much longer sometimes) to reach convergence! Consequently, **we will be using the output files that we have already generated to continue the practical**. Now, we will kill our job to free the server:

```sh
# Print the process number on the terminal
echo $pid
# Take a note of the number you will see on your terminal,
# then run "kill -9 <your_PID_number>", without quotation marks
```

If you were to run these analyses on your own (it will take many hours), however, you could use the code snippet below -- **please do not run the code below on the server because, if we all do this, we will collapse it!**

```sh
# Run from `01_PhyloBayes`
# If you are not already in this directory, please change directories
# until you are here

# First, create working directories for the chains
# we will run
for i in `seq 1 4`
do
mkdir -p {pb_catgtr,pb_gtr,pb_catlg,pb_lg}/$i
done
# Run PhyloBayes under each model,
# 4 chains per model
## A. CAT-GTR (heterogeneous)
cd pb_catgtr
for i in `seq 1 4`
do
cd $i
pb -s -d ../../../00_inp_data/prot_aln.phy -cat -gtr -x 10 500 pb_catgtr_run$i &
pid=$!
if [[ $i -eq 1 ]]
then
echo Start job for chain $i under CAT+GTR and PI process $pid > log_pb_catgtr_chain$i"_PIDval.txt"
else
echo Start job for chain $i under CAT+GTR and PI process $pid >> log_pb_catgtr_chain$i"_PIDval.txt"
fi
cd ../
done
## B. GTR (homogeneous)
cd ../pb_gtr
for i in `seq 1 4`
do
cd $i
pb -s -d ../../../00_inp_data/prot_aln.phy -ncat 1 -gtr -x 10 500 pb_gtr_run$i &
pid=$!
if [[ $i -eq 1 ]]
then
echo Start job for chain $i under GTR and PI process $pid > log_pb_gtr_chain$i"_PIDval.txt"
else
echo Start job for chain $i under GTR and PI process $pid >> log_pb_gtr_chain$i"_PIDval.txt"
fi
cd ../
done
## C. CAT+LG (heterogeneous)
cd ../pb_catlg
for i in `seq 1 4`
do
cd $i
pb -s -d ../../../00_inp_data/prot_aln.phy -cat -lg -x 10 500 pb_catlg_run$i &
pid=$!
if [[ $i -eq 1 ]]
then
echo Start job for chain $i under CAT+LG and PI process $pid > log_pb_catlg_chain$i"_PIDval.txt"
else
echo Start job for chain $i under CAT+LG and PI process $pid >> log_pb_catlg_chain$i"_PIDval.txt"
fi
cd ../
done
## D. LG (homogeneous)
cd ../pb_lg
for i in `seq 1 4`
do
cd $i
pb -s -d ../../../00_inp_data/prot_aln.phy -ncat 1 -lg -x 10 500 pb_lg_run$i &
pid=$!
if [[ $i -eq 1 ]]
then
echo Start job for chain $i under LG and PI process $pid > log_pb_lg_chain$i"_PIDval.txt"
else
echo Start job for chain $i under LG and PI process $pid >> log_pb_lg_chain$i"_PIDval.txt"
fi
cd ../
done
```

----

<details>
<summary><b>If you were to run the same analyses above but using the MPI version of `PhyloBayes` v1.9...</b></summary>
<br>

```sh
# Run from `01_PhyloBayes`
# If you are not already in this directory, please change directories
# until you are here

# Run PhyloBayes under each model,
# 4 chains per model using two threads
# (i.e., `-np 2`)
# You may want to adapt according to
# your environment
## A. CAT+GTR (heterogeneous)
cd pb_catgtr
for i in `seq 1 4`
do
cd $i
mpirun -np 2 pb_mpi -d ../../../00_inp_data/prot_aln.phy -cat -gtr -x 10 500 mpi_pb_catgtr_run$i &
pid=$!
if [[ $i -eq 1 ]]
then
echo Start job for chain $i under CAT+GTR and PI process $pid > log_pb_catgtr_chain$i"_PIDval.txt"
else
echo Start job for chain $i under CAT+GTR and PI process $pid >> log_pb_catgtr_chain$i"_PIDval.txt"
fi
cd ../
done
## B. GTR (homogeneous)
cd ../pb_gtr
for i in `seq 1 4`
do
cd $i
mpirun -np 2 pb_mpi -d ../../../00_inp_data/prot_aln.phy -ncat 1 -gtr -x 10 500 mpi_pb_gtr_run$i &
pid=$!
if [[ $i -eq 1 ]]
then
echo Start job for chain $i under GTR and PI process $pid > log_pb_gtr_chain$i"_PIDval.txt"
else
echo Start job for chain $i under GTR and PI process $pid >> log_pb_gtr_chain$i"_PIDval.txt"
fi
cd ../
done
## D. CAT+LG (heterogeneous)
cd ../pb_catlg
for i in `seq 1 4`
do
cd $i
mpirun -np 2 pb_mpi -d ../../../00_inp_data/prot_aln.phy -cat -lg -x 10 500 mpi_pb_cat_lg_run$i &
pid=$!
if [[ $i -eq 1 ]]
then
echo Start job for chain $i under CAT+LG and PI process $pid > log_pb_catlg_chain$i"_PIDval.txt"
else
echo Start job for chain $i under CAT+LG and PI process $pid >> log_pb_catlg_chain$i"_PIDval.txt"
fi
cd ../
done
## D. LG (homogeneous)
cd ../pb_lg
for i in `seq 1 4`
do
cd $i
mpirun -np 2 pb_mpi -d ../../../00_inp_data/prot_aln.phy -ncat 1 -lg -x 10 500 mpi_pb_lg_run$i &
pid=$!
if [[ $i -eq 1 ]]
then
echo Start job for chain $i under LG and PI process $pid > log_pb_lg_chain$i"_PIDval.txt"
else
echo Start job for chain $i under LG and PI process $pid >> log_pb_lg_chain$i"_PIDval.txt"
fi
cd ../
done
```

</details>

----

## Summarising output trace and tree files

Let's now work with the output files, which have been compressed and saved in directory [`pb_out`](pb_out):

```sh
# Run from `01_PhyloBayes`
# If you are not already in this directory, please change directories
# until you are here

# As we have run some tests, we will clear
# everything that we had in `01_PhyloBayes` first
for i in pb_*
do
tar -zcvf $i"_tests.tar.gz" $i
rm -r $i
done
mkdir 00_pb_tests
mv *gz 00_pb_tests
# Create directory for the data
# we will be summarising
mkdir 01_pb_results
# Now, move to directory `pb_out`,
# where we have stored the pre-computed
# results under each model
cd ../pb_out
# Extract the output files we will be
# summarising during this practical session
# and save them under the newly created
# directory `01_PhyloBayes/01_pb_results`
for i in *tar.gz
do
printf "\n[[ Extracting file "$i" ]]\n"
tar -xvf $i
name=$( echo $i | sed 's/\.tar..*//' )
mv $name ../01_PhyloBayes/01_pb_results
done
```

The most important output files that are generated by `PhyloBayes` are the following:

* `*treelist`: all sampled tree topologies with branch lengths are saved in this tree.
* `*trace`: this file contains all the summary statistics such as the log likelihood, the total tree length, the number of occupied components of the mixture, the mean site entropy, etc. The number of lines of the trace file shows the current MCMC sample size (e.g., `wc -l *trace`).

> [!IMPORTANT]
> At least two chains must be run to check whether the samples collected independently have converged toward the same target distribution. In this example, we have run 4 independent chains for each analysis.

While the chains are running, you can check chain convergence and mixing by using the in-built `PhyloBayes` programs `bpcomp` and `tracecomp`. We can therefore assess whether the posterior consensus tree is reproducible across the two independent runs we launched under each model as well as the trace plots of the summary statistics capture the sub-components of the model seem to have reached a stationary distribution and are reproducible across runs.

To check for convergence of continuous parameters of the model, you can run the `tracecomp` program, which will parse the output files `*trace`:

```sh
# Run from `01_PhyloBayes/01_pb_results/pb_catgtr`
# If you are not already in this directory, please change directories
# until you are here

# Run `tracecomp`
tracecomp -x 1 1/pb_catgtr_run1.trace 2/pb_catgtr_run2.trace 3/pb_catgtr_run3.trace 4/pb_catgtr_run4.trace
# You can also use regular expressions!
tracecomp -x 1 */*trace
# Now, you can put these commands in a loop to
# get the stats for all the runs!
cd ../
# Now you are in `01_PhyloBayes/01_pb_results`
# Run stats for all trace files inside
# all `pb_*` directories
for i in pb_*
do
cd $i
printf "\n[[ Summarising traces for dataset "$i" ... ... ]]\n"
tracecomp -x 1 */*trace
mv tracecomp.contdiff tracecomp_$i.contdiff
cd ../
done
```

This command will result in a screen output similar to the following (numerical values will vary depending on how many iterations have been completed when you run the command!) for each of the models:

```text
initialising random
seed was : 697363

setting upper limit to : 544
name                effsize     rel_diff

loglik              543         0.0778594
length              505         0.104418
alpha               331         0.196835
nmode               543         0
stat                528         0.125112
statalpha           543         0
kappa               543         0
allocent            543         0
```

> [!NOTE]
> Only the table will be saved in a file called `tracecomp.contdiff` in the same directory where the command was run (i.e., inside each `pb_*` directory!). We have renamed each file under each directory with the name of the model under which inference took place to easily keep track of each analysis.

The **effective sample size**, `effzise` column, can be used to estimate the **effective number of independent points that have been sampled by each chain**. The **discrepancy**, `rel_diff` column, is a statistic that shows the **mean deviation among the chains ran** (i.e., four chains in this case) for each of the parameters to be estimated (i.e., each column in the trace file) normalised by the within-chain standard deviation of the parameter to be estimated and averaged over all pairs of runs.

The following statistics would be **ideal**: an effective size of 1,000 and a discrepancy smaller than 0.1. Nevertheless, these values are somewhat _utopic_ within the field of phylogenomics due to the complex parameter space to be explored. Generally, as a rule of thumb:

* **Discrepancies** lower than **0.3** or slightly above and minimum **effective sizes** larger than **50** tend to yield **acceptable runs**.
* **Discrepancies** lower than **0.1** or slightly above and minimum **effective size** larger than **300** tend to yield **good runs**.

> [!NOTE]
> If we were happy with our summary statistics and decided to stop the chains, we could do so by typing `kill` (or `kill -9` to force a program to immediately be terminated) followed by the PID number linked to that process (e.g., we saw how to find this PID number before!). If you have stopped a run in `PhyloBayes` but realise that you want to run it longer, you can type `pb <name_run>`.

Next, we can also run `bpcomp` to check the differences between bipartition frequencies when exploring the sampled trees:

```sh
# Run from `pb_catgtr`
# If you are not already in this directory, please change directories
# until you are here

# Run `bpcomp`
bpcomp -x 10 1/pb_catgtr_run1.treelist 2/pb_catgtr_run2.treelist 3/pb_catgtr_run3.treelist  4/pb_catgtr_run4.treelist
# You can also use regular expressions!
bpcomp -x 10 */*treelist
# Now, you can put this in a loop to
# get the stats for all the runs!
cd ../
# Now you are in `01_PhyloBayes/01_pb_results`
# Run stats for all trace files inside
# all `pb_*` directories
for i in pb_*
do
cd $i
printf "\n[[ Summarising trees for dataset "$i" ... ... ]]\n"
bpcomp -x 10 */*treelist
mv bpcomp.bpdiff bpcomp_$i.bpdiff
mv bpcomp.bplist bpcomp_$i.bplist
mv bpcomp.con.tre bpcomp_$i.con.tre
cd ../
done
```

You will see that, apart from getting the consensus tree (i.e., output file with extension `con.tre`), you will get two additional output files:

* `*.bplist`: output file that one should read to check which bipartitions present more discrepancies between chains. The first column shows the bipartition pattern, and the asterisks, `*` show the taxa on one side of the branch and `.` taxa on the other side. E.g.: `....****....` means taxa 5, 6, 7 and 8 are separated from all the others. If you were to "cut" this branch, on one side you would have taxa 5, 6, 7, and 8 and, in the other side, you would have taxa 1, 2, 3, 4, 9, 10, 11, 12 (the order is not specified):

  ```txt
      5 ─┐              ┌─ 1, 2
      6 ─┤              │
          ●━━━━━━━━━━━━━●
      7 ─┤              │
      8 ─┘              └─ 3, 4, 9–12
  ```

  Then, you have a number showing how often the chains sampled that particular split. Then, a column with the posterior probability of that split in every chain (if we ran 4, we expect to see 4 numbers here). Lastly, we will see four numbers corresponding to the mean length of that branch in each chain. **This bipartition list is merged to generate the consensus tree as each row will help inform how the different clades are to be defined**.
* `*.bpdiff`: `meandiff` and `maxdiff` values referring to the maximum and minimum difference values in bipartition frequencies among the chains run. If we obtained `maxdiff = 1`, the program would be hinting mixing issues: at least one clade appears with probability equal to 1 in one chain and 0 in another. File `*.bplist` can be used to further investigate which bipartitions are problematic and, if the clade of interest is not affected and discrepancies between chains are low, we could potentially continue our analysis.

Now, time to explore our runs with `Tracer`!

> [!IMPORTANT]
> There seems to be a couple of `#` in the header line when running v4.9 (not output when running the MPI version), and so `Tracer` may not properly read this file. There are also two columns that we do not need (`treegen` and `time`), so we can remove the second and third column too. To implement these changes, you can run the following code snippet:
>
> ```sh
> # Run from `01_PhyloBayes/01_pb_results`
> for i in pb_*
> do
> printf "Parsing files in dir "$i" ...\n"
> cd $i
> cp */*trace .
> sed -i 's/\#//g' *trace
> for j in *trace
> do
> name=$( echo $j | sed 's/\.trace//' )
> cut -f1,4- $j > $name"_out.trace"
> rm $j
> done
> cd ../
> done
> ```

> [!WARNING]
> If you have very large trace files, you may not want to create a copy. Instead, you could directly remove the `#` -- otherwise, you may end up running out of diskspace! You may want to keep the second and third columns for reproducibility purposes but ignore them in `Tracer`.

What does each column mean in the `*trace` file?

* `loglik`: log-likelihood score.
* `length`: tree length (i.e., sum of all branch lengths, in expected substitutions per site).
* `alpha`: shape parameter of the gamma distribution used to model rate heterogeneity across sites.
* `nmode`: number of site profiles (i.e., profiles with at least one site assigned to them). The value of `nmode` may change from cycle to cycle in the MCMC, but it will always be 1 for single-profile models (i.e., when `CAT` is not enabled).
* `stat`: this tells us how specialised the amino-acid frequencies of each of the site profiles are (averaged across sites). This value is computed using [Shannon's entropy](https://people.math.harvard.edu/~ctm/home/text/others/shannon/entropy/entropy.pdf): $H = −(p_{1} ln p_{1} + p_{2} ln p_{2} + … + p_{K} ln p_{K}) = -\sum_{n=1}^{K} p_{n} \ln p_{n}$, where $K = 20$ amino acids and $p_{n}$ is the frequency of amino acid $n$ in the profile. The entropy is highest when all amino acids are equally frequent ($p_{n} = 1/20 = 0.05$; "less specialised"), which gives $H = -20 \times \frac{1}{20} \ln\frac{1}{20} = \ln 20 \approx 3$. **This is the upper limit, not the expected value: real proteins have uneven amino-acid frequencies**! Consequently, we would expect `stat` to fall just below 3 for single-profile models when `CAT` is not enabled. When using `CAT`, we would expect `stat` to drop further because each site profile concentrates on fewer amino acids (i.e., profiles become "more specialised", lower entropy). E.g.: the site profiles may be reflecting groups of AAs with similar physicochemical properties. In that regard, a low `stat` would tell you that the model has found "some structure": each profile is predictable on its own even though there may be different profiles.
* `allocent`: this tells us about the site allocation entropy (i.e., how evenly the sites are spread across the profiles). It uses the same formula as `stat`, but now $K$ is the number of profiles (i.e., `nmode`) and $p_{k}$ is the fraction of sites assigned to a given profile $k$. For instance, if all sites are assigned to one site profile (i.e., `nmode = 1`), the allocation entropy will be 0, $H = ln 1 = 0$. If `nmode = 20`, then $H = ln 20 \approx 3$. As a rule of thumb, the more even the sites are assigned to different site profiles (less specialised), the higher this value is. It is important to check `allocent` at every cycle as `nmode` may be changing cycle from cycle, and so will `allocent`.
* `statalpha`: concentration parameter of the base distribution the site profiles are drawn from. In other words, `statalpa` tells us how far site profiles are allowed to move away from the overall composition. A high concentration parameter keeps profiles close to the **average AA frequencies**, while a low value results in very peaked profiles dominated by a few amino acids. E.g. if you were to build a site profile by drawing AAs from a distribution, the more draws, the more chances you would have to get to the average AA frequencies in that site profile (high concentration). If you were to draw 5 AAs only, you may get quite an uneven sample, so you would get very peaks for specific AAs while nothing for others (low concentration, dispersed). In that regard, high `statalpha` mean that the profiles are concentrated around the average composition, while peaked profiles mean the opposite. When `CAT` is not enabled, there is only one profile (`nmode = 1`), thus `statalpha` is not used and the default value is 20 (to be safely ignored).
* `kappa`: concentration parameter of the Dirichlet process (i.e., tendency for the model to create new profiles). Higher values lead to more profiles, that is why this parameter correlates strongly with `nmode`. When the `CAT` model is not enabled, `kappa` is not used, and so it keeps a constant value that changes between chains but can be safely ignored.
* `rrent`: entropy of the relative exchangeability (i.e., how unequal the rates of substitution between pairs of amino acids are). Following the equations above for entropy, and if we were to assume the same rate for all 190 AA pairs, $H = ln 190 \approx 5.25$. Consequently, lower values than that would assume that exchanges are not equal and that some of them are much more frequent than others. This parameter is only reported if `GTR` is enabled.
* `meanrr`: mean of the relative exchangeability rates. If ~1, the rates are scaled to an average of 1, so it is mainly useful for checking that the chain behaves sensibly. Like `rrent`, this column is only reported when exchangeability rates are estimated under `GTR`.

Now, some questions for you!

* What are the model parameters that are more similar across runs regardless of enabling the `CAT` model?
* Why do we get `nmode = 1`, `statalpa = 20`, and `allocent = 0` under models `GTR` and `LG`?
* How many **site profiles** (on average) are used under models `CAT+GTR` and `CAT+LG`? [HINT]: check the CIs and traces for a closer look!
* For models that used `CAT`, how does the composition of these site profiles look like (`statalpha`)? How specialised do you think the site profiles are (`stat`)?

## Model selection: cross-validation

We are going to compare the various models we have ran for each dataset by conducting a cross-validation (CV) approach.

> [!NOTE]
> Please note that, for very large datasets, this approach may be too computationally demanding, and so other methods such as the widely applicable information criterion (wAIC) could be used instead.

To run a CV analysis with our dataset, we will first need to generate pairs of **learning** and **test** subsets. Ideally, we would generate 10 replicates of such pairs but, to keep computational costs low, we will only generate 1 replicate:

```sh
# Run from `01_PhyloBayes`
# If you are not already in this directory, please change directories
# until you are here

# Generate 1 learning/test subset
mkdir 02_modsel_CV
cd 02_modsel_CV
mkdir 00_learntest
cd 00_learntest
cvrep -nrep 1 -nfold 10 -d ../../../00_inp_data/prot_aln.phy cvb
# Go back to `02_modsel_CV
cd ../
```

> [!IMPORTANT]
> Option `-nfold` specifies that, for each replicate, we assign 90% of our simulated protein dataset will be assigned to the "learning" dataset and 10% to the "test" dataset that will be used during CV. The learning/test replicates will be saved in a file which name starts with prefix `cvb`. E.g. as we have 1 replicate, we would see the following files being generated: `cv0_learn.ali` + `cv0_test.ali`. Nevertheless, if more replicates were to be generated, you would see pairs of subsets such as `cv1_learn.ali` + `cv1_test.ali`,  `cv2_learn.ali` + `cv2_test.ali`, etc.

Once we have our pair learning/test subset, we will run `PhyloBayes` on the learning subset under different models and a fixed tree topology to save computational time. These analyses should take between 5 to 15 minutes per run.

> [!NOTE]
> If we are too many and running so many analyses at once would be too much for the server, we can take turns. Alternatively, you can also work with pre-computed results (more on this after the code snippet).

```sh
# Run from `02_modsel_CV`
# If you are not already in this directory, please change directories
# until you are here

# Run pb on the learning subset under different models
mkdir 01_learn_runpb
cd 01_learn_runpb
# Copy the consensus tree topology inferred from
# one of the previous runs. E.g.: CAT+GTR
cp ../../01_pb_results/pb_catgtr/bpcomp_pb_catgtr.con.tre .
# We will sample every iteration to avoid too much computation
mkdir cat_gtr
## CAT+GTR
cd cat_gtr
pb -d ../../00_learntest/cvb0_learn.ali -T ../bpcomp_pb_catgtr.con.tre -cat -gtr -x 1 500 CATGTRcvb0_learn.ali &
pid=$!
echo Start job for CAT+GTR and PI process $pid > log_cv_cat_gtr_PIDval.txt
cd ../
## GTR
mkdir gtr
cd gtr
pb -d ../../00_learntest/cvb0_learn.ali -T ../bpcomp_pb_catgtr.con.tre -ncat 1 -gtr -x 1 500 GTRcvb0_learn.ali &
pid=$!
echo Start job for GTR and PI process $pid > log_cv_gtr_PIDval.txt
cd ../
## CAT+LG
mkdir cat_lg
cd cat_lg
pb -d ../../00_learntest/cvb0_learn.ali -T ../bpcomp_pb_catgtr.con.tre -cat -lg -x 1 500 CATLGcvb0_learn.ali &
pid=$!
echo Start job for CAT+LG and PI process $pid > log_cv_cat_lg_PIDval.txt
cd ../
## LG
mkdir lg
cd lg
pb -d ../../00_learntest/cvb0_learn.ali -T ../bpcomp_pb_catgtr.con.tre -ncat 1 -lg -x 1 500 LGcvb0_learn.ali &
pid=$!
echo Start job for LG and PI process $pid > log_cv_lg_PIDval.txt
cd ../
```

Now, we can calculate the likelihood values for the test subset for each model:

<details>
<summary><b>If you are using your own results...</b></summary>
<br>

```sh
# Run from `02_modsel_CV/01_learn_runpb`
# If you are not already in this directory, please change directories
# until you are here

## Options when running `readcv`:
##  * `-rep 0` means that we are summarising samples for the
##     first replicate (i.e. "0")
##  * `-x 20 1` means that we will be discarding the first
##     20 points as burn-in, then take every sample thereafter
#
# We will need to copy the test subset in each directory
## CAT+GTR
cd cat_gtr
cp ../../00_learntest/cvb0_test.ali .
readcv -rep 0 -x 20 1 CATGTR cvb
## GTR
cd ../gtr
cp ../../00_learntest/cvb0_test.ali .
readcv -rep 0 -x 20 1 GTR cvb
## CAT+LG
cd ../cat_lg
cp ../../00_learntest/cvb0_test.ali .
readcv -rep 0 -x 20 1 CATLG cvb
## LG
cd ../lg
cp ../../00_learntest/cvb0_test.ali .
readcv -rep 0 -x 20 1 LG cvb
cd ../
# Lastly, we collect all likelihood values
# and do pairwise comparisons using one
# of the models (e.g., CAT+GTR) as the reference
cp */*\.cv .
sumcv -nrep 1 CATGTR GTR CATLG LG cvb
```

</details>

<details>
<summary><b>If you are using pre-defined results...</b></summary>
<br>

```sh
# Run from `01_PhyloBayes`
# If you are not already in this directory, please change directories
# until you are here

## Options when running `readcv`:
##  * `-rep 0` means that we are summarising samples for the
##     first replicate (i.e. "0")
##  * `-x 20 1` means that we will be discarding the first
##     20 points as burn-in, then take every sample thereafter
#
# We will need to untar the pre-calculated results, we will
# save them in a separate directory
mkdir 02_modsel_CV_precalc
cd 02_modsel_CV_precalc
cp ../../pb_cv_out/modsel_CV.tar.gz .
tar  -xvf modsel_CV.tar.gz
rm modsel_CV.tar.gz
# Collect all likelihood values
# and do pairwise comparisons using one
# of the models (e.g., CAT+GTR) as the reference
cd 01_learn_runpb
cp */*\.cv .
sumcv -nrep 1 CATGTR GTR CATLG LG cvb
```

</details>
<br>

The results are summarised as follows as screen output (you may see different numbers as your test/learn datasets may be different, but the patterns observed should be similar!):

```text
models compared         mean score +- stdev     #times model is best

GTR versus CATGTR : -0.094 +/- 0        0
CATLG versus CATGTR : 0.614 +/- 0       1
LG versus CATGTR : 0.5433 +/- 0 0

positive scores: better than reference model (CATGTR)
```

> [!NOTE]
> Column `#times model is best` is not relevant here because it is the number of cross-validation replicates in which that model had the highest score. We only had one replicate (for computational purposes), so that column is not informative with the current settings (more replicates would be required to compare which model "wins" overall!).

As shown above, we can see all the pairwise comparisons having the `CAT+GTR` model as the reference model. The score is the log-likelihood difference against the reference model so... **what evolutionary model do you think we simulated the data with**?

----

<details>
<summary><b>Reveal only after you have had a guess! No spoilers!</b></summary>
<br>

We simulated a 12-taxon alignment consisting of 50 AA residues ([`prot_aln.phy`](00_inp_data/prot_aln.phy)) using the LG substitution matrix under the empirical+F model implemented in the `PAML` program `evolver` specifying the following settings:

* Alpha value for the gamma distribution used to account for rate heterogeneity: 0.76634
* Number of categories to discretise the gamma distribution: 4
* Tree length: 0.408202
* Phylogeny (Newick format): `((G:0.02140600000000001,(H:0.004251000000000005,(I:0.013632999999999978,(J:6.680000000000019E-4,(K:0.024740000000000012,L:0.009313000000000016):0.02864):0.01876999999999998):0.01661500000000002):0.003263999999999989):0.0191145,(A:0.01153499999999999,(B:0.008105000000000001,(C:0.011129,(D:0.042204000000000005,(E:3.429999999999961E-4,F:0.09346699999999998):5.099999999999549E-5):0.012188000000000004):0.023247000000000004):0.026403999999999983):0.019114500000000013);`
* AA substitution model: empirical+F model (`3`) using the LG exchangeability rates
* AA frequencies:

  ```text
  0.08795 0.07309 0.03045 0.04980 0.00873 0.03193 0.06778 0.07890 0.01988 0.07401
  A R N D C Q E G H I
  0.09850 0.05890 0.02529 0.03450 0.03928 0.04833 0.05270 0.00543 0.02701 0.08754
  L K M F P S T W Y V
  ```

The abovementioned settings are ML estimates that were obtained when analysing a bacterial dataset with `CODEML`.

</details>

----

Based on what we have done today and what we have been discussing so far during the course, let's go back to the questions we started with and address them all together!

* What do you think about our inference results? Are the inferred parameter values close to those we used to simulate our dataset?
* If you were to carry out these analyses again, would you change anything? If so, which steps would you change and why?

<hr>
<br>

Hope you have enjoyed today's Bayesian phylogeny inference practical and... See you on Friday to learn more about Bayesian timetree inference with `PAML` :muscle: !

<br>
<br>
