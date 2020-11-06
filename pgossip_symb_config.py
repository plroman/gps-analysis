# used to store some config info when running pgossip_symb* programs

import importlib
import sys
from optparse import (OptionParser,BadOptionError,AmbiguousOptionError)

class Config:
    do_print_output = True

config = Config()

def run_module(module):
    if module not in sys.modules:
        mod = importlib.import_module(module)
    else:
        mod = importlib.import_module(module)
        importlib.reload(mod)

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

parser = PassThroughOptionParser() #OptionParser()
parser.add_option("-l", "--latex", help="print raw latex",
                  dest="print_raw_latex", action="store_true", default=False)
parser.add_option("-t", "--text", help="use text only, no matplotlib graphics",
                  dest="only_text", action="store_true", default=False)

(options, args) = parser.parse_args()
