# Compartment based analysis of the GPS protocol [TPDS'23]

This repository contains the compartment analysis of the GPS protocol presented in the paper

**Differentiated consistency for worldwide gossips**, by
Davide Frey, Achour Mostefaoui, Matthieu Perrin, Pierre-Louis Roman, and François Taïani,
IEEE Transactions on Parallel and Distributed Systems (TPDS), Volume 34, Issue 1, 2023 (15p.), doi:10.1109/TPDS.2022.3209150

# Downloading and running the analysis

The analysis takes the form of a jupyter notebook and a few python files.
You will need numpy, sympy, matplotlib, ipython, optparse, and jupyter installed to run it.

To run the analysis you will need to clone the repository, using your preferred method, for instance
```
git clone git@gitlab.inria.fr:ftaiani/gps-analysis.git
```

Then you'll need to run a jupyter notebook:
```
$ jupyter-3.5 notebook gps-analysis-notebook.ipynb
```

Some python files can be executed standalone. For instance, type
```
$ ./pgossip_symb_primary.py -h
```
to learn more.

# Dependencies

Besides a jupyter installation with a Python kernel, the Python code relies on the following modules:

- IPython
- sympy
- functools
- importlib
- matplotlib
- numpy

The code has been tested with Python 3.5.9, jupyter-notebook 6.1.1, ipython 7.9.0, matplotlib 3.0.3, numpy 1.18.5, and
sympy 1.0.
