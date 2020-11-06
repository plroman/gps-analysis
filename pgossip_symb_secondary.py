#!/usr/bin/env python

# This file contains the derivation of analytical formulas for
# secondary nodes in the GPS protocol [SRDS16]. It builds on
# 'pgossip_symb_primary.py', which it imports as a module (causing its
# execution).

from sympy import *
from IPython.display import display, Latex, Markdown
# from optparse import OptionParser
from optparse import (OptionParser,BadOptionError,AmbiguousOptionError)

from pgossip_symb_config import config, options

import matplotlib.pyplot as plt
import numpy as np
import sys

old_do_print_output = config.do_print_output
config.do_print_output = False
from pgossip_symb_primary import *
config.do_print_output = old_do_print_output

init_printing(order='rev-lex')

print("\n***************************************")
print("Compartment Analysis of Secondary Nodes")
print("***************************************\n")

S00rm1      = Symbol("S^{r-1}_{0,0}")
S00rp1      = Symbol("S^{r+1}_{0,0}")
S00r        = Symbol("S^r_{0,0}")
DeltaS00rm1 = Symbol("\Delta^{r-1}(S_{0,0})")
DeltaS00r   = Symbol("\Delta^{r}(S_{0,0})")

S10rm1      = Symbol("S^{r-1}_{1+,0}")
S10rp1      = Symbol("S^{r+1}_{1+,0}")
S10r        = Symbol("S^r_{1+,0}")

S11rm1      = Symbol("S^{r-1}_{1+,1}")
S11rp1      = Symbol("S^{r+1}_{1+,1}")
S11r        = Symbol("S^r_{1+,1}")

P20rm1      = Symbol("P^{r-1}_{2+,0}")
P20r        = Symbol("P^r_{2+,0}")

P21rm1      = Symbol("P^{r-1}_{2+,1}")

P00rm2      = Symbol("{P^{r-2}_{0,0}}")

print("Let's introduce the following function gammaPS:")

S           = Symbol("s")
betaS       = Symbol("beta_S")
# betaS_val   = fanout/(S-1)
betaS_val   = fanout/S

# betaPS       = Symbol("\\beta_{P\\to S}")
# betaPS_val   = fanout/S

gammaS = Function("\\gamma_{S}",nargs=1)

# def gammaPS_definition(x,y):
#     return (1-betaPS)**(x)*(1 - betaS)**(y)

def gammaS_definition(x):
    return (1 - betaS)**(x)

my_display(Eq(gammaS(x),gammaS_definition(x)))

print("where")
# my_display(Eq(betaPS,betaPS_val))
my_display(Eq(betaS ,betaS_val ))

my_print("For simplicity we will assume in the analysis for a secondary node might select itself when gossiping a message, so that we do not have to distinguish between sender and receiver in terms of probability of receiving a gossip message, or to distinguish between broadcasts from primary nodes to secondary ones on one hand, from broadcasts within secondary nodes on the other.")

# print("betaPS is the probability that a S node receives a message gossiped by a P node.")
# print("betaS is the probability that a S node receives a message gossiped by a S node.")
# print("(gammaPS(x,y) is the probability that a S node receives no message in a round in which x messages are sent by P nodes to S nodes, and y messages from S nodes to S nodes.")

print("Primary Nodes from 2 compartments send messages to secondary nodes in round r-1: P20, P21, and these messages are received during round r")

sendS2S      = Symbol("\mathit{send}_{S}")
sendP2S      = Symbol("\mathit{send}_{P\\to S}")

EqNbSenderPScdry = Eq(sendP2S,P20rm1+P21rm1)
my_display(EqNbSenderPScdry)

print("Secondary nodes from S10 send messages to secondary nodes in round r-1, which are received in round r")

EqNbSenderScdry = Eq(sendS2S,S10rm1)
my_display(EqNbSenderScdry)

print("so the probability of receiving no secondary message for a secondary node during round r is")

proba_no_message_sdary = (1-betaS)**(P20rm1+P21rm1+S10rm1)

my_display(proba_no_message_sdary)

print("Probability of receiving no secondary message, expressed with gammaS")

proba_no_message_sdary = proba_no_message_sdary.subs\
    (gammaS_definition(P20rm1+P21rm1+S10rm1),gammaS(P20rm1+P21rm1+S10rm1))
my_display(proba_no_message_sdary)

# print("Probability of receiving at least one message")
# proba_at_least_1_msg_sdary = 1 - proba_no_message_sdary
# my_display(proba_at_least_1_msg_sdary)


print("Definition of DeltaS00r (DeltaS00rEq1)")
DeltaS00rEq1 = Eq(DeltaS00r,S00rp1-S00r)
my_display(DeltaS00rEq1)
DeltaS00rm1Eq1 = Eq(DeltaS00rm1,S00r-S00rm1)

# print("Nodes leaving S00r are those receiving at least one message DeltaS00r (DeltaS00rEq2)")
# DeltaS00rEq2 = Eq(DeltaS00r,-S00r*proba_at_least_1_msg_sdary)
# my_display(DeltaS00rEq2)

# print("Substituing DeltaS00rEq1 in DeltaS00rEq2")
# DeltaS00rEq2 = DeltaS00rEq2.subs(DeltaS00rEq1.lhs,DeltaS00rEq1.rhs)
# my_display(DeltaS00rEq2)
# print("Solving the previous equation (EqS00rp1)")
# formulaS00rp1 = solve(DeltaS00rEq2,S00rp1)[0]

print("Node remaining in S00rp1 are those from S00r having received no message in round r")

EqS00rp1 = Eq(S00rp1,S00r*proba_no_message_sdary)
my_display(EqS00rp1)

print("Nodes in S10rm1 are those leaving S00rm1 (S10rm1Equation)")

S10rm1Equation = Eq(S10rm1,-DeltaS00rm1)
my_display(S10rm1Equation)
S10rm1Equation = S10rm1Equation.subs(DeltaS00rm1Eq1.lhs,DeltaS00rm1Eq1.rhs)
my_display(S10rm1Equation)

P10rm1      = Symbol("P^{r-1}_{1,0}")
P22r        = Symbol("P^{r}_{2+,2}")
P22rm1      = Symbol("P^{r-1}_{2+,2}")
DeltaP22rm1 = Symbol("\Delta^{r-1}(P_{2+,2})")
DeltaP11rm1 = Symbol("\Delta^{r-1}(P_{1,1})")

print("Looking now at P20rm1 + P21rm1, we have (DeltaP22rm1P20rm1PlusP20rm1Eq)")
DeltaP22rm1P20rm1PlusP20rm1Eq= Eq(P20rm1 + P21rm1,DeltaP22rm1)
my_display(DeltaP22rm1P20rm1PlusP20rm1Eq)

print("using")
nodeConservation= Eq(DeltaP00rm1+DeltaP11rm1+DeltaP22rm1,0)
my_display(nodeConservation)

print("we get (valP20rm1PlusP20rm1)")
formulaDeltaP22rm1 = solve(nodeConservation,DeltaP22rm1)[0]
DeltaP22rm1P20rm1PlusP20rm1Eq =\
    DeltaP22rm1P20rm1PlusP20rm1Eq.subs(DeltaP22rm1,formulaDeltaP22rm1)
my_display(DeltaP22rm1P20rm1PlusP20rm1Eq)

DeltaP22rm1Def = Eq(DeltaP22rm1,P22r-P22rm1)
DeltaP11rm1Def = Eq(DeltaP11rm1,P11r-P11rm1)

valP20rm1PlusP20rm1 =\
    DeltaP22rm1P20rm1PlusP20rm1Eq.subs([[DeltaP00rm1Def.lhs,DeltaP00rm1Def.rhs],
                                        [DeltaP11rm1Def.lhs,DeltaP11rm1Def.rhs]])
my_display(valP20rm1PlusP20rm1)

print("Substituing S10rm1Equation, valP20rm1PlusP20rm1 in EqS00rp1 gives")

EqS00rp1 = EqS00rp1.subs([[S10rm1Equation.lhs     ,S10rm1Equation.rhs  ],
                          [valP20rm1PlusP20rm1.lhs,valP20rm1PlusP20rm1.rhs]])
my_display(EqS00rp1)
my_display(EqS00rp1.replace(gammaS(X),gammaS_definition(X)))

u, v, w = symbols("u v w")

print("Let's introduce the following function h:")
h =  Function("h",nargs=6)

xidefinition_formula = EqS00rp1.rhs.subs([ [P00r,x], [P00rm1,y], [P11r,z],
                                           [P11rm1,u], [S00r,v], [S00rm1,w]])

def h_definition(x_new,y_new,z_new,u_new,v_new,w_new):
    return xidefinition_formula.subs([ [x,x_new], [y,y_new], [z,z_new],
                                       [u,u_new], [v,v_new], [w,w_new] ])

my_display(Eq(h(x,y,z,u,v,w),h_definition(x,y,z,u,v,w)))
my_display(Eq(h(x,y,z,u,v,w),h_definition(x,y,z,u,v,w).replace(gammaS(X),gammaS_definition(X))))
my_display(Eq(h(x,y,z,u,v,w),
              h_definition(x,y,z,u,v,w)
              .replace(gammaS(X),gammaS_definition(X))
              .subs({betaS:betaS_val})
))


print("Expressing S00rp1 using h (S00rp1Eq2):")
S00rp1Eq2 =\
    Eq(EqS00rp1.lhs,EqS00rp1.rhs\
       .subs(h_definition(P00r,P00rm1,P11r,P11rm1,S00r,S00rm1),\
             h(P00r,P00rm1,P11r,P11rm1,S00r,S00rm1)))
my_display(S00rp1Eq2)
