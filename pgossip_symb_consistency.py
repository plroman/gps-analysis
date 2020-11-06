#!/usr/bin/env python

# This file contains tools to analytically compute the consistency
# levels of primary and secondary nodes in the GPS protocol
# [SRDS16]. It builds on the analatical formulas and tools found in
# 'pgossip_symb_primary.py', 'pgossip_symb_secondary.py', and
# 'pgossip_symb_eval.py', which it imports as modules (causing their
# execution).

from sympy import *
from IPython.display import display, Latex
# from optparse import OptionParser
from optparse import (OptionParser,BadOptionError,AmbiguousOptionError)

from pgossip_symb_config import config, options

import matplotlib.pyplot as plt
import numpy as np
import sys
import math
import functools
import json

from matplotlib.ticker import MaxNLocator

symb_consistency_old_do_print_output = config.do_print_output
config.do_print_output = False
from pgossip_symb_primary   import *
from pgossip_symb_secondary import *
from pgossip_symb_eval      import *
config.do_print_output = symb_consistency_old_do_print_output

init_printing(order='rev-lex')

class GPS_consistency_evaluator(GPS_evaluator):
    def __init__(self,P,S,f,nb_rounds,nb_msgs):
        super().__init__(P,S,f)
        self.nb_rounds = nb_rounds
        self.nb_msgs   = nb_msgs
        self.S     = S
        self.P     = P
        self.compute_up_to_maxrounds(self.nb_rounds)

    # Returns the probability that message 'msg_id' has been
    # received at the start of round 'round_nb' by nodes of type
    # 'node_type' ("P" ou "S"). Follows the scenario presented in
    # the paper.
    @functools.lru_cache(maxsize=1048576)
    def prob_msg(self,round_nb, msg_id, node_type):
        if (round_nb<msg_id):
            return 0 # msg msg_id has not been sent yet
        total    = getattr(self,node_type)
        nodes_no_msg = getattr(self,node_type+"00")
        return (1-nodes_no_msg[round_nb-msg_id]/total)

    # Returns the probability that all messages below 'msg_id_max'
    # (excluded) have been received, *and* that messages starting
    # with 'msg_id_max' have not been received. Follows the
    # scenario presented in the paper.
    @functools.lru_cache(maxsize=1048576)
    def prob_all_received_up_to(self,round_nb, msg_id_max, node_type):
        accu = 1
        for i in range(0,msg_id_max): # msg_id_max first id not considered
            accu = accu * self.prob_msg(round_nb,i,node_type) # proba of having received this message
        for i in range(msg_id_max,self.nb_msgs):
            accu = accu * (1-self.prob_msg(round_nb,i,node_type)) # proba of not having received this message
        return accu

    # In the scenario presented in the paper, a node is consistent
    # if all the messages it has received form a sequence in the
    # implicit total order between messages. This method returns
    # the probability that nodes of type 'node_type' ("P" ou "S")
    # are consistent by summing the probabilities that messages
    # form a sequence (using prob_all_received_up_to(..)) for all
    # sequence length up to self.nb_msgs.
    def prob_consistent(self,round_nb, node_type):
        accu = 0
        for i in range(0,self.nb_msgs+1): # +1 required as we want i to go up to self.nb_msgs
            accu = accu + self.prob_all_received_up_to(round_nb, i, node_type)
        return accu

    # use prob_consistent(..) to compute the inconsistency per
    # round.
    def compute_inconsistency(self):
        if hasattr(self,"P_inconsist") and hasattr(self,"S_inconsist"):
            return # lazy eval
        self.P_inconsist = [ 1 - self.prob_consistent(r,"P") for r in range(0,self.nb_rounds)]
        self.S_inconsist = [ 1 - self.prob_consistent(r,"S") for r in range(0,self.nb_rounds)]

    def max_inconsistency(self, node_type):
        self.compute_inconsistency()
        inconsist_arr_name = node_type + "_inconsist"
        return max(getattr(self,inconsist_arr_name))

    # computes the average latency of a message over all nodes
    # receiving this message before round nb_rounds
    def average_latency(self,node_type):
        no_msg = getattr(self,node_type+"00")
        deltas = [ no_msg[i]-no_msg[i+1] for i in range(0,nb_rounds-1)]
        return np.average(np.arange(0,nb_rounds-1), weights=deltas)

    # computes the std deviation of latency of a message over all
    # nodes receiving this message before round nb_rounds
    def std_latency(self,node_type):
        no_msg    = getattr(self,node_type+"00")
        deltas    = np.array([ no_msg[i]-no_msg[i+1] for i in range(0,nb_rounds-1)])
        latencies = np.arange(0,nb_rounds-1)
        avg       = np.average(latencies, weights=deltas)
        var       = np.average((latencies-avg)**2, weights=deltas)
        return math.sqrt(var)

    # returns the (fractional, interpolated) round when a given
    # ratio of recipients of a node type have been reached
    def centile_latency(self,node_type,ratio):
        no_msg = getattr(self,node_type+"00")
        total  = getattr(self,node_type)
        r = 0
        while (1-no_msg[r]/total)<ratio:
            r+=1
        # r such that ratio not reached in round r-1, but
        # surpassed or equal in round r
        ratio_rm1 = 1-no_msg[r-1]/total
        ratio_r   = 1-no_msg[r  ]/total
        result = r-1 + (ratio-ratio_rm1)/(ratio_r-ratio_rm1)
        return result

    # returns the delay between the round when the first 'ratio'
    # of recipients receive the message, and the last 'ratio' of
    # receive it.
    def intercentile_jitter(self,node_type,ratio):
        return\
        self.centile_latency(node_type,1-ratio)-\
        self.centile_latency(node_type,  ratio)
    
        
P      = 100000
S      = 1000000-P
fanout = 10
nb_rounds = 20
nb_msgs   = 10
    
consistency_eval = GPS_consistency_evaluator(P,S,fanout,nb_rounds,nb_msgs)

print("max inconsistency 'P'", consistency_eval.max_inconsistency("P"))
print("max inconsistency 'S'", consistency_eval.max_inconsistency("S"))

print("avg latency 'P'      ", consistency_eval.average_latency("P"))
print("avg latency 'S'      ", consistency_eval.average_latency("S"))

print("std latency 'P'      ", consistency_eval.std_latency("P"))
print("std latency 'S'      ", consistency_eval.std_latency("S"))

consistency_eval.compute_inconsistency()

inconsistency_vs_round_10minus1 = {
    "P":consistency_eval.P_inconsist,
    "S":consistency_eval.S_inconsist
}

file_name = "inconsistency_vs_round_10minus1.json"

print("Saving inconsistency by round to \""+file_name+"\".")
with open(file_name, "w") as write_file:
    json.dump(inconsistency_vs_round_10minus1,write_file,indent=2)


if config.do_print_output and not options.only_text:
    print("Plotting consistency evolution")

    plt.plot(np.arange(0,nb_rounds),consistency_eval.P_inconsist,label="P")
    plt.plot(np.arange(0,nb_rounds),consistency_eval.S_inconsist,label="S")
    axes = plt.gca()
    axes.set_ylim([None,0.08])
    plt.legend(loc="center right")
    plt.xlabel("round")
    plt.ylabel("inconsistent nodes (%)")
    plt.xticks(np.arange(0,nb_rounds,np.ceil(nb_rounds/10)))
    plt.gca().yaxis.set_major_formatter(mtick.PercentFormatter(1,decimals=0))

    plt.show()
