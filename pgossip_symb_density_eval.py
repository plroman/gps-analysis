#!/usr/bin/env python

# This file contains tools to analytically compute the latency and
# consistency levels of primary and secondary nodes in the GPS
# protocol [SRDS16] when the density of primary nodes changes. It
# builds on the analatical formulas and tools found in
# 'pgossip_symb_primary.py', 'pgossip_symb_secondary.py',
# 'pgossip_symb_eval.py', and 'pgossip_symb_consistency.py', which it
# imports as modules (causing their execution).

from sympy import *
from IPython.display import display, Latex
# from optparse import OptionParser
from optparse import (OptionParser,BadOptionError,AmbiguousOptionError)

from pgossip_symb_config import config

import matplotlib.pyplot as plt
import numpy as np
import sys
import math

from matplotlib.ticker import MaxNLocator

old_do_print_output = config.do_print_output
config.do_print_output = False
from pgossip_symb_primary     import *
from pgossip_symb_secondary   import *
from pgossip_symb_eval        import *
from pgossip_symb_consistency import *
config.do_print_output = old_do_print_output

init_printing(order='rev-lex')

class DensityEval:
    def __init__(self,N,f,nb_rounds,nb_msgs):
        self.nb_rounds = nb_rounds
        self.nb_msgs   = nb_msgs
        self.N         = N  # total nb nodes
        self.fanout    = f
        self.d_to_eval = {} # for each density value an evaluator

    # Creates evaluator object for given density on demand
    def get_eval_for_d(self,d):
        if not d in self.d_to_eval:
            P = d*self.N
            S = N-P
            self.d_to_eval[d] = GPS_consistency_evaluator(P,S,self.fanout,self.nb_rounds,self.nb_msgs)
            print("*",end="")
        return self.d_to_eval[d]

    def max_inconsistency(self, d, node_type):
        return self.get_eval_for_d(d).max_inconsistency(node_type)

    def average_latency(self, d, node_type):
        return self.get_eval_for_d(d).average_latency(node_type)

    def std_latency(self, d, node_type):
        return self.get_eval_for_d(d).std_latency(node_type)

N         = 1000000
fanout    = 10
nb_rounds = 20
nb_msgs   = 10
    
density_eval = DensityEval(N,fanout,nb_rounds,nb_msgs)


for d in [0.1,0.01,0.001,0.00002]:
    print("density =",d)
    print("P",density_eval.max_inconsistency(d,"P"))
    print("S",density_eval.max_inconsistency(d,"S"),"\n")

# plotting latency x inconsitency graph

# picking density over range 1e-04 to 0.1, favoring power of 10s

#pattern          = np.array([1.5,2,2.5,3,3.5,4,4.5,5,6,7,8,9,10])
pattern          = np.array([2,3,4,5,6,8,10])
repeated_pattern = [pattern*10**i for i in range(-4,-1)]
density_array    = [x for pat in repeated_pattern for x in pat]

inconst_P = [ density_eval.max_inconsistency(d,"P") for d in density_array ]
inconst_S = [ density_eval.max_inconsistency(d,"S") for d in density_array ]

print()

info_plot_P = {"markerfacecolor":"none","marker":"^","label":"P"}
info_plot_S = {"markerfacecolor":"none","marker":"o","label":"S"}

print("Plotting inconsitency vs. density graph")
plt.plot(density_array,inconst_P,**info_plot_P)
plt.plot(density_array,inconst_S,**info_plot_S)
plt.legend(loc="center right")
plt.xlabel("density")
plt.ylabel("inconsistent nodes")
plt.gca().set_ylim([0,None])
plt.show()

latency_P = [ density_eval.average_latency(d,"P") for d in density_array ]
latency_S = [ density_eval.average_latency(d,"S") for d in density_array ]

print("Plotting latency vs. density graph")
plt.plot(density_array,latency_P,**info_plot_P)
plt.plot(density_array,latency_S,**info_plot_S)
plt.legend(loc="center right")
plt.xlabel("density")
plt.ylabel("latency")
plt.gca().set_ylim([0,None])
plt.show()

print("Plotting  inconsitency vs. latency graph")
plt.plot(latency_P,inconst_P,**info_plot_P)
plt.plot(latency_S,inconst_S,**info_plot_S)
plt.legend(loc="lower center")
plt.xlabel("latency")
plt.ylabel("inconsistent nodes")
plt.gca().set_ylim([0,None])

for d in [0.001,0.01,0.1]:
    index = density_array.index(d)
    plt.annotate("d="+str(d),
                 xy=(latency_P[index], inconst_P[index]), xycoords='data',
                 xytext=(-10,-48), textcoords='offset points',
                 arrowprops=dict(arrowstyle="->"))
    plt.annotate("d="+str(d),
                 xy=(latency_S[index], inconst_S[index]), xycoords='data',
                 xytext=(-60,2), textcoords='offset points',
                 arrowprops=dict(arrowstyle="->"))
plt.show()

