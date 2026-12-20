#!/usr/bin/env python3
"""Evaluate [CF^4] P_gq^(3)(x); no colour factor or coupling is included."""
import argparse
import json
from pathlib import Path
import mpmath as mp
from lux_numeric import ROOT,Evaluator

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('x',nargs='+',help='Real x values strictly between zero and one; decimal strings preserve near-endpoint inputs.')
    parser.add_argument('--data',type=Path,default=ROOT/'build/lux-numeric-b-v1')
    parser.add_argument('--digits',type=int,default=18)
    args=parser.parse_args();evaluate=Evaluator(args.data)
    print(json.dumps(dict(conventions='CF^4 coefficient of P_gq^(3), a_s=alpha_s/(4*pi); CF^4 and a_s^4 are not included.',
                          values=[dict(x=x,P=mp.nstr(evaluate(x),args.digits)) for x in args.x]),indent=2))
