# used to store some config info when running pgossip_symb* programs

import importlib
import sys

class Config:
    do_print_output = True

config = Config()

def run_module(module):
    if module not in sys.modules:
        mod = importlib.import_module(module)
    else:
        mod = importlib.import_module(module)
        importlib.reload(mod)
