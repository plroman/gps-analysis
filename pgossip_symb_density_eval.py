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
import matplotlib.ticker as mtick

symb_density_old_do_print_output = config.do_print_output
config.do_print_output = False
from pgossip_symb_primary     import *
from pgossip_symb_secondary   import *
from pgossip_symb_eval        import *
from pgossip_symb_consistency import *
config.do_print_output = symb_density_old_do_print_output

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

    def intercentile_jitter(self, d, node_type, ratio):
        return self.get_eval_for_d(d).intercentile_jitter(node_type,ratio)

    # Writes to a json file a dictionnary density_value -> (P|S) ->
    # array of (P or S) infected nodes by round
    def dissemination_by_density_to_json_file(self,dens_arr,file_name):
        print("Saving dissemination for density values in",dens_arr,"to \""+file_name+"\"")
        out_dict = {}
        for d in dens_arr:
            dict_for_d = {}
            eval = self.get_eval_for_d(d)
            # Taking complement of P00 and S00 to measure propagation
            dict_for_d["P"] = [ (eval.P00[0] - x)/eval.P00[0] for x in eval.P00]
            dict_for_d["S"] = [ (eval.S00[0] - x)/eval.S00[0] for x in eval.S00]
            out_dict[d]=dict_for_d

        with open(file_name, "w") as write_file:
            json.dump(out_dict,write_file,indent=2)

            
N         = 1000000
fanout    = 10
nb_rounds = 20
nb_msgs   = 10
    
density_eval = DensityEval(N,fanout,nb_rounds,nb_msgs)

density_eval.dissemination_by_density_to_json_file(
    [0.1,0.01,0.001],"dissemination_by_round_by_density.json")
print()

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

info_plot_P = {"markerfacecolor":"none","marker":"^","label":"P"}
info_plot_S = {"markerfacecolor":"none","marker":"o","label":"S"}

def plot_yvalue_vs_density(density_arr,yvalue_P,yvalue_S,ylabel,ymin=0):
    if options.only_text or not config.do_print_output:
        return
    print("Plotting",ylabel,"vs. density graph")
    plt.plot(density_arr,yvalue_P,**info_plot_P)
    plt.plot(density_arr,yvalue_S,**info_plot_S)
    plt.legend(loc="center right")
    plt.xlabel("density")
    plt.gca().set_xscale('log')
    plt.ylabel(ylabel)
    plt.gca().set_ylim([ymin,None])
    plt.show()

inconst_P = [ density_eval.max_inconsistency(d,"P") for d in density_array ]
inconst_S = [ density_eval.max_inconsistency(d,"S") for d in density_array ]

print()

plot_yvalue_vs_density(density_array,inconst_P,inconst_S,"inconsitency")

latency_P = [ density_eval.average_latency(d,"P") for d in density_array ]
latency_S = [ density_eval.average_latency(d,"S") for d in density_array ]

plot_yvalue_vs_density(density_array,latency_P,latency_S,"latency")
    
std_latency_P = [ density_eval.std_latency(d,"P") for d in density_array ]
std_latency_S = [ density_eval.std_latency(d,"S") for d in density_array ]

plot_yvalue_vs_density(density_array,std_latency_P,std_latency_S,"std dev latency",ymin=None)

jitter_P = [ density_eval.intercentile_jitter(d,"P",0.01) for d in density_array ]
jitter_S = [ density_eval.intercentile_jitter(d,"S",0.01) for d in density_array ]

plot_yvalue_vs_density(density_array,jitter_P,jitter_S,"jitter latency")

lat_std_lat_vs_density_data = {
    "density": density_array,
    "latency": {
        "P": latency_P,
        "S": latency_S
    },
    "std_latency": {
        "P": std_latency_P,
        "S": std_latency_S
    }
}

file_name = "lat_std_lat_vs_density_data.json"
print("Saving latency and std dev latency data vs density to \""+file_name+"\".")
with open(file_name, "w") as write_file:
    json.dump(lat_std_lat_vs_density_data,write_file,indent=2)

def plot_yvalue_vs_latency(latency_P,yvalue_P,latency_S,yvalue_S,ylabel="inconsistent nodes",percent=True):
    if options.only_text or not config.do_print_output:
        return
    print("Plotting",ylabel,"vs. latency graph")
    plt.plot(latency_P,yvalue_P,**info_plot_P)
    plt.plot(latency_S,yvalue_S,**info_plot_S)
    plt.legend(loc="lower center")
    plt.xlabel("latency")
    plt.ylabel(ylabel)
    plt.gca().set_ylim([0,None])
    if percent:
        plt.gca().yaxis.set_major_formatter(mtick.PercentFormatter(1,decimals=0))

    for d in [0.001,0.01,0.1]:
        index = density_array.index(d)
        plt.annotate("d="+str(d),
                     xy=(latency_P[index], yvalue_P[index]), xycoords='data',
                     xytext=(-10,-48), textcoords='offset points',
                     arrowprops=dict(arrowstyle="->"))
        plt.annotate("d="+str(d),
                     xy=(latency_S[index], yvalue_S[index]), xycoords='data',
                     xytext=(-60,2), textcoords='offset points',
                     arrowprops=dict(arrowstyle="->"))
    plt.show()

plot_yvalue_vs_latency(latency_P,jitter_P,latency_S,jitter_S,ylabel="jitter",percent=False)

plot_yvalue_vs_latency(latency_P,std_latency_P,latency_S,std_latency_S,ylabel="std dev latency",percent=False)

plot_yvalue_vs_latency(latency_P,inconst_P,latency_S,inconst_S)
    
print("Investigating oscillating behavior in inconsistency of primaries\n")

print("Going down to 2 messages for simplicity")

N         = 1000000
fanout    = 10
nb_rounds = 20
nb_msgs   = 2

density_eval = DensityEval(N,fanout,nb_rounds,nb_msgs)

pattern          = np.array([2,3,4,5,6,8,10])
repeated_pattern = [pattern*10**i for i in range(-4,-1)]
density_array    = [x for pat in repeated_pattern for x in pat]

inconst_P = [ density_eval.max_inconsistency(d,"P") for d in density_array ]
inconst_S = [ density_eval.max_inconsistency(d,"S") for d in density_array ]

print()
plot_yvalue_vs_latency(latency_P,inconst_P,latency_S,inconst_S)

def plot_inconst_density_per_round(node_type,round_arr):
    if options.only_text or not config.do_print_output:
        return
    print("Plotting inconsitency vs. density graph for \""+str(node_type)+"\" nodes and different rounds")
    for r in round_arr:
        inconst_P_R = [ 1-density_eval.get_eval_for_d(d).prob_consistent(r,node_type)
                        for d in density_array ]
        plt.plot(density_array,inconst_P_R,markerfacecolor="none",marker="^",label="r="+str(r))

    global_inconst_per_density = [ density_eval.max_inconsistency(d,node_type) for d in density_array ]
        
    plt.plot(density_array,[inc + 0.0005 for inc in global_inconst_per_density],color="k",
             marker=".",markerfacecolor="none",dashes=[1, 2],label="max")

    plt.gca().set_xscale('log')
    plt.legend(loc="center right")
    plt.xlabel("density")
    plt.ylabel("inconsistent nodes")
    plt.gca().yaxis.set_major_formatter(mtick.PercentFormatter(1,decimals=0))
    plt.show()

plot_inconst_density_per_round("P",[3,4,5,6])
plot_inconst_density_per_round("S",[5,6,7,8])

print("Looking at 20 messages")

N         = 1000000
fanout    = 10
nb_rounds = 20
nb_msgs   = 20

density_eval = DensityEval(N,fanout,nb_rounds,nb_msgs)

pattern          = np.array([2,3,4,5,6,8,10])
repeated_pattern = [pattern*10**i for i in range(-4,-1)]
density_array    = [x for pat in repeated_pattern for x in pat]

inconst_P = [ density_eval.max_inconsistency(d,"P") for d in density_array ]
inconst_S = [ density_eval.max_inconsistency(d,"S") for d in density_array ]

print()
plot_yvalue_vs_density(density_array,inconst_P,inconst_S,"inconsitency")
plot_yvalue_vs_latency(latency_P,inconst_P,latency_S,inconst_S)

