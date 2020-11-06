#!/usr/bin/env python

# This file contains tools for the numerical evaluation of the
# analytical formulas for primary and secondary nodes in the GPS
# protocol [SRDS16]. It builds on 'pgossip_symb_primary.py' and
# 'pgossip_symb_secondary.py', which it imports as modules (causing
# their execution).

from sympy import *
from IPython.display import display, Latex
# from optparse import OptionParser
from optparse import (OptionParser,BadOptionError,AmbiguousOptionError)

from pgossip_symb_config import config

import matplotlib.pyplot as plt
import matplotlib.ticker as mtick
import numpy as np
import sys
import json

symb_eval_old_do_print_output = config.do_print_output
config.do_print_output = False
from pgossip_symb_primary   import *
from pgossip_symb_secondary import *
config.do_print_output = symb_eval_old_do_print_output


init_printing(order='rev-lex')

# Evaluating the function f,g, and h using the following steps
# 1) for given value of exp parameters (nb nodes, fanout, etc.) precompute f, g, and h
# 2) recursively compute compartment values

print("f, and g depend on gammaP, h depends on gammaPS, we create version \
without this dependencies getting down to fanout (f), number of primary (p), \
and number of seconadray (s)")

f_def_raw = f_definition(x,y)  .replace(gammaP2(X),gammaP2_definition(X)).subs({betaP:betaP_val})
g_def_raw = g_definition(x,y,z).replace(gammaP2(X),gammaP2_definition(X)).subs({betaP:betaP_val})

my_display(Eq(f(x,y)  ,f_def_raw))
my_display(Eq(g(x,y,z),g_def_raw))

print("Simplifying g somewhat")
term = P*(1-betaP_val)
g_def_raw = g_def_raw.subs(term,term.cancel())

my_display(Eq(g(x,y,z),g_def_raw))

h_def_raw = h_definition(x,y,z,u,v,w).replace(gammaS(X),gammaS_definition(X))\
                                     .subs({betaS:betaS_val}
                                     )

my_display(Eq(h(x,y,z,u,v,w),h_def_raw))

# Liberating the variable P, S, and fanout to use for actual values

P_symb = P
S_symb = S
f_symb = fanout

class GPS_evaluator:
    def __init__(self,P,S,f):
        subs_dict = {P_symb:P,S_symb:S,f_symb:f}
        self.f_precomp = f_def_raw.subs(subs_dict)
        self.g_precomp = g_def_raw.subs(subs_dict)
        self.h_precomp = h_def_raw.subs(subs_dict)

        self.f = lambdify((x,y)        , self.f_precomp)
        self.g = lambdify((x,y,z)      , self.g_precomp)
        self.h = lambdify((x,y,z,u,v,w), self.h_precomp)

        self.fanout  = f
        self.density = P/(P+S)
        

        # FT04Sep20: The following init assumes an application level
        # sends during round 0 may originate from any node, which then
        # contacts f primary nodes duirng round 0. These f messages
        # are received during round 1 and become visible at the start
        # of round 2
                           
        self.P00=[P,P,P-f] # message sent in round 0 to f nodes,
                           # received/processed during round 1, so
                           # only visible at start of round 2
        self.P11=[0,0,f]
        self.P22=[0,0,0]

        self.S00=[S,S,S]
        self.S11=[0,0,0]

        # FT04Sep20: The following init a send starts at a primary
        # node (which is contacted by the sender)

        # self.P00=[P,P-1]
        # self.P11=[0,1]
        # self.P22=[0,0]

        # self.S00=[S,S]
        # self.S11=[0,0]
        

    # def f(self,x_val,y_val):
    #     return N(self.f_precomp.subs({x:x_val,y:y_val}))

    # def g(self,x_val,y_val,z_val):
    #     return N(self.g_precomp.subs({x:x_val,y:y_val,z:z_val}))

    # def h(self,x_val,y_val,z_val,u_val,v_val,w_val):
    #     return N(self.h_precomp.subs({x:x_val,y:y_val,z:z_val,u:u_val,v:v_val,w:w_val}))

    def compute_round(self):
        P00, P11, P22, S00, S11 = self.P00, self.P11, self.P22, self.S00, self.S11
        P00_next = self.f(P00[-1],P00[-2])
        P11_next = self.g(P00[-1],P00[-2],P11[-1])
        P22_next = (P00[-1]+P11[-1]+P22[-1])-P00_next-P11_next
        S00_next = self.h(P00[-1],P00[-2],P11[-1],P11[-2],S00[-1],S00[-2])
        S11_next = (S00[-1]+S11[-1])-S00_next

        P00.append(P00_next)
        P11.append(P11_next)
        P22.append(P22_next)

        S00.append(S00_next)
        S11.append(S11_next)

    def compute_up_to_maxrounds(self,max_rounds):
        for i in range(len(self.P00),max_rounds):
            self.compute_round()

    def to_json_file(self,file_name):
        print("Saving compartments to file \""+file_name+"\"")
        out_dict = {}
        for compart in ["P00", "P11", "P22", "S00", "S11", "fanout", "density"]:
            out_dict[compart]=getattr(self,compart)
        with open(file_name, "w") as write_file:
            json.dump(out_dict,write_file,indent=2)
            
N      = 1000000
d      = 10**-1
P      = N*d
S      = N-P
fanout = 10
        
print("Precomputing with P="+str(P)+",S="+str(S)+",fanout="+str(fanout))

evaluator = GPS_evaluator(P,S,fanout)
#my_display(Eq(f(x,y)        ,evaluator.f_precomp))
#my_display(Eq(g(x,y,z)      ,evaluator.g_precomp))
#my_display(Eq(h(x,y,z,u,v,w),evaluator.h_precomp))

nb_rounds = 10

evaluator.compute_up_to_maxrounds(nb_rounds)

def plot_compartment_vs_round(evaltor,comparts,ylabel,percent=True):
    if config.do_print_output and not options.only_text:
        print("Plotting evolution of "+" ".join(comparts)+" in each round")

        for compart in comparts:
            yvalues = getattr(evaltor,compart)
            if percent:
                nodeType = compart[0] # 'P' or 'S'
                total    = getattr(evaltor,nodeType+"00")[0]
                yvalues  = [y/total for y in yvalues]
            plt.plot(np.arange(0,nb_rounds),yvalues, label=compart)

        if percent:
            plt.gca().yaxis.set_major_formatter(mtick.PercentFormatter(1,decimals=0))

        plt.xticks(np.arange(0,nb_rounds))
        plt.legend(loc="center right")
        plt.xlabel("round")
        plt.ylabel(ylabel)

        plt.show()

evaluator.to_json_file("comparts_by_round_d10-3.json")
        
plot_compartment_vs_round(evaluator,["P00","P11","P22"],"%Primary nodes")
plot_compartment_vs_round(evaluator,["S00","S11"],"%Secondary nodes")        
