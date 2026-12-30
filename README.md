# **NEMO** - Photophysics with the Nuclear Ensemble Method

##  Version 1.3.2

[![made-with-python](https://img.shields.io/badge/Made%20with-Python-1f425f.svg)](https://www.python.org/)
[![license](https://img.shields.io/github/license/LeonardoESousa/NEMO?style=plastic)]()
[![down](https://img.shields.io/pypi/dm/nemophoto)]()
[![maint](https://img.shields.io/maintenance/yes/2026)]()
[![commit](https://img.shields.io/github/last-commit/LeonardoESousa/NEMO?style=plastic)]()
[![CodeFactor](https://www.codefactor.io/repository/github/leonardoesousa/nemo/badge)](https://www.codefactor.io/repository/github/leonardoesousa/nemo)


Fluorescence, phosphorescence and intersystem crossing (ISC) rate calculations. Absorption, fluorescence and phosphorescence spectrum simulations. Förster radius and singlet exciton diffusion length estimates. Interfaces with the QChem package. 

[TDA phosphorescence uses SOC diagonalization by default. See input requirements and ISC diagnostics.](SOC.md)

<img src="Tutorial/logo.png" alt="Alt Text" width="2000">


Table of Contents
=================
<!--ts-->
* [Cite as:](#cite-as)
* [What does this program do?](#what-does-this-program-do)
* [What is necessary to use it?](#what-is-necessary-to-use-it)
* [How to install it?](#how-to-install-it)
* [How to use it?](#how-to-use-it)
* [Tutorial](https://github.com/LeonardoESousa/NEMO/blob/main/Tutorial/Tutorial.md)
* [Changelog](https://github.com/LeonardoESousa/NEMO/blob/main/changelog.md)   

<!--te-->

## Cite as:

> 1- [de Sousa, Leonardo Evaristo, and Piotr de Silva. "Unified framework for photophysical rate calculations in tadf molecules." Journal of Chemical Theory and Computation 17.9 (2021): 5816-5824](https://pubs.acs.org/doi/full/10.1021/acs.jctc.1c00476)

>  2 - [de Sousa, Leonardo Evaristo, and Piotr de Silva. "Photophysics of Solvated Molecules: Computational Protocol Combining Nuclear Ensemble and Nonequilibrium State-Specific Solvation Methods." The Journal of Physical Chemistry A (2023)](https://pubs.acs.org/doi/full/10.1021/acs.jpca.3c03533).

## What does this program do?

1.  Photophysics with TD(A)-DFT/EOM-CCSD:
    - Calculates fluorescence and phosphorescence rates from an excited state.
    - Calculates ISC rates from a given singlet state to several triplet states and vice-versa.
    - Absorption, Fluorescence and Phosphorescence spectrum simulations.
    - Rate calculations and spectra include vibrational contributions and state specific solvation effects.
2.  Exciton properties:   
    - Calculates the Förster radius for transfers between two molecules of equal or different type.
    - Estimates singlet exciton diffusion lengths.

    
## What is necessary to use it?

 -  The program requires that the **QChem** quantum chemistry software be installed, since it interfaces with it.

 -  The first step for running spectrum calculations is providing either a QChem or Gaussian log file for a frequency calculation in the $S_0$, $S_n$ or $T_n$ state, if the goal is computing an absorption, fluorescence or phosphorescence spectrum, respectively. All frequencies must be real.  

 -  For calculating ISC rates from the $S_n$ state to different triplet states, a QChem or Gaussian frequency calculation at the $S_n$ state must be provided.

 -  Similarly, for reverse ISC rates from the $T_n$ state to different singlet states, a QChem or Gaussian frequency calculation at the $T_n$ state must be provided.
 
 -  To obtain the estimates of Förster radius, fluorescence lifetimes and singlet exciton diffusion lengths, it is necessary to first perform both absorption and fluorescence spectra calculations for the molecule of interest.

## How to install it?

Run:

`pip install nemophoto`

To get the latest commit, run:

`pip install git+https://github.com/LeonardoESousa/NEMO`

Alternatively, clone the repository to your computer. Inside the **NEMO** folder, run:

`pip install .`

Once installed, you should be able to run the program from any folder by just using the `nemo` command.

## How to use it?

Here is a quick guide on how to use the software. For a detailed tutorial, click [here](https://github.com/LeonardoESousa/NEMO/blob/main/Tutorial/Tutorial.md).

1. Initial steps:
    - Create a folder for your project. Add the log file for the frequency calculation to your folder. You must also provide a QChem input file containing the `$rem` section with the settings you wish to apply in the ensemble calculations (e.g. functional, basis set, omega value etc). An example of such file (template.in) is provided [here](https://github.com/LeonardoESousa/NEMO/tree/main/batch_examples).
    - A frequency calculation in the $S_0$ state is suitable for computing an absorption spectrum. For fluorescence spectra and/or ISC rates calculations from $S_n$ states to triplet states, a $S_n$ frequency calculation is expected. Finally, for phosphorescence spectra and/or rISC rates calculations from $T_n$ states to singlet states, a $T_n$ frequency calculation is expected.  
    - Run the `nemo` command. Choose option 1 and follow the instructions to select the parameters of the calculation. This includes the dielectric constant and refractive index of the medium. This information will be used to obtain state-specific solvent corrections to the TD(A)-DFT energies.  
    - Add a bash script file to the folder named `batch.sh`. This file depends on which batch system you use. Examples of this file for users of slurm or task spooler (ts) are presented [here](https://github.com/LeonardoESousa/NEMO/tree/main/batch_examples).
    - Run the `nemo` command again, choose option 2 and follow the instructions. Alternatively, just run all calculations created in the Geometries folder. Once the calculations are running, you may use option 3 to check the progress or option 4 to abort.

### Resuming option 2 on Slurm

Use the [Slurm batch wrapper](batch_examples/batch.sh), or add
`# NEMO_BACKEND=slurm` to your own `batch.sh` and make its submission command
`exec sbatch --parsable YOUR_JOB_WRAPPER "$1"`. Use one submission per call,
run in the existing `Geometries` working directory, and use the local Slurm
cluster. The wrapper must print one numeric job ID (or the standard
`Submitted batch job ID` line) on stdout. Slurm's `squeue` and `sacct` must be
available to the submitting user. Untagged wrappers, including Task Spooler,
continue to use the original runner.

After a login-node reboot, run option 2 again in the same project with the
same thread count and batch size. The watcher will reattach to recorded queued
and running jobs, validate the logs after Slurm reports completion, and submit
only geometries it has not already submitted. Check `nemo-slurm.log` for status.
While the watcher runs, edit `limit.lx` in the project directory to a positive
integer to change the maximum number of queued and running batches. The watcher
reads it before each new submission (normally polling every 30 seconds).
Increasing the limit allows more batches to be submitted; decreasing it waits
until the number of active batches falls below the new limit, without canceling
any accepted jobs. An invalid or empty value pauses new submissions until corrected.
Option 4, or removing `limit.lx`, stops new submissions without canceling jobs
that Slurm has accepted.

Keep the `Geometries/.nemo-slurm` journal, the input files, and the batch
wrappers unchanged during the run. Jobs launched before enabling this mode
have no receipts and aren't adopted automatically; wait for those jobs and
their old watcher to stop before migrating. Archive any incomplete legacy
logs before starting the new runner. If Slurm is temporarily unavailable,
the watcher waits without submitting. If it cannot prove that a submission
was accepted or rejected (for example, the login node rebooted before the job
ID could be saved), it stops for manual reconciliation and never guesses or
resubmits. Failed jobs and their logs are not automatically retried.

2. For absorption spectrum simulations:
    - Once all calculations from step 1 are done, run the `nemo` command and choose option 5. Follow the instructions to set the parameters and the spectrum will be generated. 

3. For photophysical rates:
    - Once all calculations from step 1 are done, run the `nemo` command and choose option 6. Follow the instructions to set the parameters. Three files will be generated: an Ensemble file, with data from the ensemble of geometries; a differential_rate file, with the emission spectrum; a rates file, with all available rates (-> denote radiative transitions and ~> denote ISC transitions). 

4. IMPORTANT:
    - You may choose to calculate spectra and rates with different solvent dielectric constant and refractive index than the ones selected as input in Option 1. To do so, **NEMO** will resort to the extrapolation procedure described in [this paper](https://pubs.acs.org/doi/full/10.1021/acs.jpca.3c03533) to adjust the results to the new solvent. 

5. For exciton properties:
    - For exciton properties, you must first calculate the fluorescence and absorption spectra of the donor and acceptor molecules of interest to you. Copy both spectra to a folder and inside this folder run the `nemo` command. Choose option 7. Follow the instructions to set the calculation parameters. A file will be generated with all the information. Importantly, diffusion length estimates are only sensible if donor and acceptor molecules are of the same kind. These estimations follow from the procedures described in: [de Sousa, L. E., Bueno, F. T., e Silva, G. M., da Silva Filho, D. A., & de Oliveira Neto, P. H. (2019). Fast predictions of exciton diffusion length in organic materials. Journal of Materials Chemistry C, 7(14), 4066-4071.](https://pubs.rsc.org/en/content/articlehtml/2019/tc/c9tc00153k) 


For better visualization of results, consider using  [**NEMOview**](https://github.com/LeonardoESousa/nemoview). 

## 2.1 rates and time-dependent emission

Use 2.x CSV ensembles. Rebuild 1.x ensembles from compatible electronic
logs or use the generating 1.x version. New paired TDDFT files record
the PCM correction and vacuum-root assignment scores in match_s1, etc.

```python
from nemo.nemo import Molecule

mol = Molecule("Ensemble_S1_.lx", "Ensemble_T1_.lx")
solvent = (2.38, 1.496)
rates = mol.rates(solvent)
pop = mol.kinetics(solvent, initial_state="S1")
print(pop.attrs["channel_yields_percent"])
print(pop.attrs["unresolved_yields_percent"])
```

Molecule.rates returns local rates in inverse seconds. Prob is the local
branching percentage for each transition among retained channels from
its own source. The initial_state argument has moved to kinetics. ISC and
reverse ISC compete as outgoing rates. Only kinetics follows their subsequent
fate. By default, each spin with more than two roots reserves two upper
roots for matching and retains at least the highest uploaded source.
Pass states=(5, 5) to both calls to override the cutoffs. Ensemble.rate
continues to expose the individual source's untrimmed rate table.

Kinetics uses log-spaced time in seconds, populations in percent, and PL
in photons per second per initial excitation. Integrated yields include
recycling. A missing excited-state destination relaxes instantly through
any missing ranks to the nearest lower available state of its own spin.
Without such a state its population stays unresolved. No additional decay
to S0 is inferred. Inspect pop.attrs["relaxation_targets"] for these routes.
For early 2.x ensembles missing dipole changes, explicitly choose
legacy_reorganization=True on Molecule to use final-state-only solvent
reorganization. This does not restore all historical equations.
