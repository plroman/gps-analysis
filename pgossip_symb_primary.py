#!/usr/bin/env python

# This file contains the derivation of analytical formulas for primary
# nodes in the GPS protocol [SRDS16].

from sympy import *
from IPython.display import display, Latex

# from optparse import OptionParser
from optparse import (OptionParser,BadOptionError,AmbiguousOptionError)

class PassThroughOptionParser(OptionParser):
    """
    An unknown option pass-through implementation of OptionParser.

    When unknown arguments are encountered, bundle with largs and try again,
    until rargs is depleted.  

    sys.exit(status) will still be called if a known argument is passed
    incorrectly (e.g. missing arguments or bad argument types, etc.)        
    """
    def _process_args(self, largs, rargs, values):
        while rargs:
            try:
                OptionParser._process_args(self,largs,rargs,values)
            except (BadOptionError,AmbiguousOptionError) as e:
                largs.append(e.opt_str)
                
# Things to do
# - TODO Add names on x and y axis of figures
# - DONE compute P00r and plot

# FT13Jul17 use for plotting and numeric applications
import matplotlib.pyplot as plt
import numpy as np
import sys
from pgossip_symb_config import config

parser = PassThroughOptionParser() #OptionParser()
parser.add_option("-l", "--latex", help="print raw latex",
                  dest="print_raw_latex", action="store_true", default=False)

(options, args) = parser.parse_args()

# correcting sympy bug deactiviting all latex printing
# https://github.com/ipython/ipython/issues/4275
# import IPython
# ip = IPython.core.getipython.get_ipython()
# ip.display_formatter.formatters['text/latex'].enabled = True

init_printing(order='rev-lex')

# From https://stackoverflow.com/questions/53377801/jupyter-notebook-vs-jupyter-console-display-of-markdown-and-latex-html-etc

def my_display(m):
    if not config.do_print_output: return
    display(m)
    if options.print_raw_latex:
        print(latex(m))

def my_print(m):
    display({'text/plain':m,
             'text/markdown':m},
            raw=True)
        
x, y, z = symbols("x y z")

fanout      = Symbol("\mathsf{f}")
P           = Symbol("p")
betaP       = Symbol("beta_P")
betaP_val   = fanout/P

P00rm1      = Symbol("{P^{r-1}_{0,0}}")
P00rp1      = Symbol("P^{r+1}_{0,0}")
P00r        = Symbol("{P^r_{0,0}}")
DeltaP00rm1 = Symbol("\Delta^{r-1}(P_{0,0})")
DeltaP00r   = Symbol("\Delta^{r}(P_{0,0})")
# Used for pattern matching when replacing a function by its definition 
X           = Wild("X")
Y           = Wild("Y")

print("\n*************************************")
print("Compartment Analysis of Primary Nodes")
print("*************************************\n")

print("Probability of receiving no primary message")
proba_no_message = (1 - betaP)**(-DeltaP00rm1)
my_display(proba_no_message)
print("Probability of receiving no primary message, expressed from P00r and P00rm1")
proba_no_message = proba_no_message.subs(DeltaP00rm1,P00r-P00rm1)
my_display(proba_no_message)

# Definting gammaP
print("Let's introduce the following function gammaP:")
# gammaP      = Function("gamma_P",nargs=2)

# def gammaP_definition(x,y):
#     return (1 - betaP)**(y-x)

gammaP2 = Function("gamma_P",nargs=1)

def gammaP2_definition(x):
    return (1 - betaP)**(x)

my_display(Eq(gammaP2(x),gammaP2_definition(x)))

print("Probability of receiving no primary message, expressed with gammaP")
proba_no_message = proba_no_message.subs(gammaP2_definition(P00rm1-P00r),gammaP2(P00rm1-P00r))
my_display(proba_no_message)
print("Probability of receiving at least one message")
proba_at_least_1_msg = 1 - proba_no_message
my_display(proba_at_least_1_msg)
print("Definition of DeltaP00r (DeltaP00rEq1)")
DeltaP00rEq1 = Eq(DeltaP00r,P00rp1-P00r)
my_display(DeltaP00rEq1)
print("Nodes leaving P00r are those receiving at least one message DeltaP00r (DeltaP00rEq2)")
DeltaP00rEq2 = Eq(DeltaP00r,-P00r*proba_at_least_1_msg)
my_display(DeltaP00rEq2)
print("Substituing DeltaP00rEq1 in DeltaP00rEq2 (DeltaP00rEq2)")
DeltaP00rEq2b = DeltaP00rEq2.subs(DeltaP00rEq1.lhs,DeltaP00rEq1.rhs)
my_display(DeltaP00rEq2b)
print("Solving the previous equation")
formulaP00rp1 = solve(DeltaP00rEq2b,P00rp1)[0]
my_display(Eq(P00rp1,formulaP00rp1))

print("Let's introduce the following function f:")
f =  Function("f",nargs=2)

fdefinition_formula = formulaP00rp1.subs([ [P00r,x], [P00rm1,y] ])

def f_definition(x_new,y_new):
    return fdefinition_formula.subs([ [x,x_new], [y,y_new] ])

my_display(Eq(f(x,y),f_definition(x,y)))
my_display(Eq(f(x,y),f_definition(x,y).replace(gammaP2(X),gammaP2_definition(X))))

print("Expressing P00rp1 using f:")
my_display(Eq(P00rp1,formulaP00rp1.subs(f_definition(P00r,P00rm1),f(P00r,P00rm1))))

print("Probability of receiving exactly one message")
proba_exactly_1_msg = binomial(-DeltaP00rm1,1)*betaP*(1-betaP)**(-DeltaP00rm1-1)
my_display(proba_exactly_1_msg)
print("Simplifying probability of receiving exactly one message")
proba_exactly_1_msg = combsimp(proba_exactly_1_msg)
my_display(proba_exactly_1_msg)
print("Definition of DeltaP00rm1 (DeltaP00rm1Def)")
DeltaP00rm1Def = Eq(DeltaP00rm1,P00r-P00rm1)
my_display(DeltaP00rm1Def)
print("Substituing DeltaP00rm1Def in proba_exactly_1_msg")
proba_exactly_1_msg = combsimp(proba_exactly_1_msg).subs(DeltaP00rm1Def.lhs,DeltaP00rm1Def.rhs)
my_display(proba_exactly_1_msg)
print("Probability of receiving exactly one message, expressed with gammaP")
proba_exactly_1_msg = (1/(1-betaP))*powsimp(proba_exactly_1_msg*(1-betaP)).subs(gammaP2_definition(P00rm1-P00r),
                                                                  gammaP2(P00rm1-P00r))

# proba_exactly_1_msg = proba_exactly_1_msg.subs(gammaP2_definition(P00rm1-P00r-1),gammaP2(P00rm1-P00r-1))
my_display(proba_exactly_1_msg)

P11rm1      = Symbol("P^{r-1}_{1,1}")
P11rp1      = Symbol("P^{r+1}_{1,1}")
P11r        = Symbol("P^r_{1,1}")
DeltaP11rm1 = Symbol("\Delta^{r-1}(P_{1,1})")
DeltaP11r   = Symbol("\Delta^{r}(P_{1,1})")


print("Definition of DeltaP11r (DeltaP11rEq1)")
DeltaP11rEq1 = Eq(DeltaP11r,P11rp1-P11r)
my_display(DeltaP11rEq1)

P10r        = Symbol("P^r_{1,0}")
P21r        = Symbol("P^r_{2+,1}")

print("Nodes enter P11r from P10r, and leave through P21r (DeltaP11rEq2)")

DeltaP11rEq2 = Eq(DeltaP11r,P10r-P21r)
my_display(DeltaP11rEq2)

print("P10r are the nodes from P00r receiving exactly one message in round r (P10rEq)")
P10rEq = Eq(P10r,P00r*proba_exactly_1_msg)
my_display(P10rEq)

print("P21r are the nodes from P11r receiving one or more messages in round r (P21rEq)")
P21rEq = Eq(P21r,P11r*proba_at_least_1_msg)
my_display(P21rEq)

print("Substituting P10rEq and P21rEq in DeltaP11rEq2 yields")
DeltaP11rEq2 = DeltaP11rEq2.subs([[P10rEq.lhs,P10rEq.rhs],[P21rEq.lhs,P21rEq.rhs]])
my_display(DeltaP11rEq2)

print("Substituing DeltaP11rEq1 in DeltaP11rEq2")
DeltaP11rEq2 = DeltaP11rEq2.subs(DeltaP11rEq1.lhs,DeltaP11rEq1.rhs)
my_display(DeltaP11rEq2)

print("Solving the previous equation")
DeltaP11rEq2 = Eq(DeltaP11rEq2.lhs+P11r,DeltaP11rEq2.rhs+P11r)
formulaP11rp1 = DeltaP11rEq2.rhs.collect(P11r).collect(gammaP2(P00rm1-P00r))
my_display(Eq(P11rp1,formulaP11rp1))

print("Let's introduce the following function g:")
g =  Function("g",nargs=3)

gdefinition_formula = formulaP11rp1.subs([ [P00r,x], [P00rm1,y], [P11r,z] ])

def g_definition(x_new,y_new,z_new):
    return gdefinition_formula.subs([ [x,x_new], [y,y_new], [z,z_new] ])

my_display(Eq(g(x,y,z),g_definition(x,y,z)))
my_display(Eq(g(x,y,z),g_definition(x,y,z).replace(gammaP2(X),gammaP2_definition(X))))

print("Expressing P11rp1 using g:")
my_display(Eq(P11rp1,formulaP11rp1.subs(g_definition(P00r,P00rm1,P11r),g(P00r,P00rm1,P11r))))

nb_total_rounds = 5 # small number to start

P00_syms = [Symbol("P_{0,0}^" + str(i)) for i in range(0,nb_total_rounds)]




P00_vals = []           # contains the unfolded expressions of P00r
P00_vals.append(P)         # P00^0 (round 0)
P00_vals.append(P-fanout)  # P00^1 (round 1)

def P00rp1_recurse(P00r,P00rm1):
    res = f_definition(P00r,P00rm1)
    res = res.replace(gammaP2(X),gammaP2_definition(X))
#    res = res.replace(betaP,fanout/(P-1))
    res = simplify(res)
    return res

P00_vals.append(P00rp1_recurse(P00_vals[-1],P00_vals[-2])) # P00^2
P00_vals.append(P00rp1_recurse(P00_vals[-1],P00_vals[-2])) # P00^3
P00_vals.append(P00rp1_recurse(P00_vals[-1],P00_vals[-2])) # P00^4

print("Applying the recursion relation on P00 we get:")

for i in range(0,nb_total_rounds):
    my_display(Eq(P00_syms[i],P00_vals[i]))

print("Defining alpha and beta as follows")

alpha, beta = symbols("alpha beta")
alpha_val = (P-fanout)
beta_val  = 1-betaP

my_display(Eq(alpha,alpha_val))
my_display(Eq(beta ,beta_val))

for i in range(0,nb_total_rounds):
    P00_vals[i] = P00_vals[i].subs({beta_val:beta,alpha_val:alpha})
    my_display(Eq(P00_syms[i],P00_vals[i]))

print("Defining the function eta as follows")

eta = Function("\eta",nargs=1)

def eta_definition(x):
    return P-alpha*beta**x

my_display(Eq(eta(x),eta_definition(x)))
my_display(Eq(eta(x),eta_definition(x).subs({beta:beta_val,alpha:alpha_val})))

print("Expressing P00_r using eta, alpha and beta")

for i in range(0,nb_total_rounds):
    P00_vals[i] = P00_vals[i].replace(eta_definition(X),eta(X))
    my_display(Eq(P00_syms[i],P00_vals[i]))

print("Expressing P00_r using eta, beta_P, P and fanout")

for i in range(0,nb_total_rounds):
    P00_vals[i] = P00_vals[i].subs({beta:beta_val,alpha:alpha_val})
    my_display(Eq(P00_syms[i],P00_vals[i]))

eta_round_rm2 = Function("eta^{\circ r-2}",nargs=1)

print("More generally we have for r>=2")

P00r_from_eta_round_rm2 = P00_vals[4].subs(eta(eta(fanout)),eta_round_rm2(fanout))

my_display(Eq(P00r,P00r_from_eta_round_rm2))

# lambdify and graph drawing

eta_def_p_fanout = eta_definition(x).subs({beta:beta_val,alpha:alpha_val}).subs({betaP:betaP_val})

nb_nodes_val      = 1000000 # 1 million, as in paper
fanout_val        = 10      # as in paper
density           = 10**-3  # smallest value
P_val             = nb_nodes_val * density

eta_def_p_fanout_applied = eta_def_p_fanout.subs({P:P_val,fanout:fanout_val})

my_display(Eq(eta(x),eta_def_p_fanout_applied))

lam_eta = lambdify(x, eta_def_p_fanout_applied)

# %matplotlib inline # matplotlib shown inline in an ipyhton console

x_values = np.arange(0., P_val, P_val*0.01) # values on x axis

if config.do_print_output:
    print("Plotting eta for values of paper")
    plt.plot(x_values,lam_eta(x_values)) # showing value of eta
    plt.show()

# Plotting evolution of P00r in each round

# First computing lam_eta_recusive_n as needed (lazily)

eta_recusive_n_values = [ fanout_val ]

def lam_eta_recursive_n(n):
    for i in range(len(eta_recusive_n_values),n+1):
        # nothing happens if we already know the result
        eta_recusive_n_values.append( lam_eta( eta_recusive_n_values[i-1] ) )
    return eta_recusive_n_values[n]

# FT13Jul17: stopped here. Use earlier formulas to populate by round
# FT04Aug20: resuming

P00r_values = []

# Computing values for round 0 and 1

for r in range(0,2):
    P00r_values.append( P00_vals[r]
                        .subs({betaP  : betaP_val}) # for some reason, must happen first
                        .subs({P      : P_val,
                               fanout : fanout_val}) )

# Beyond round 2 (included), we use P00r_from_eta_round_rm2

P00r_from_eta_round_rm2_substituted = \
    P00r_from_eta_round_rm2.subs({betaP  : betaP_val})\
                         .subs({P      : P_val, fanout : fanout_val})
for r in range(2,10):
   P00r_values.append(P00r_from_eta_round_rm2_substituted
                      .subs(eta_round_rm2(fanout_val),lam_eta_recursive_n(r-2)))

if config.do_print_output:
    print("Plotting evolution of P00r in each round")
    plt.plot(np.arange(0,10),P00r_values) # showing value of P00r
    plt.show()
   
