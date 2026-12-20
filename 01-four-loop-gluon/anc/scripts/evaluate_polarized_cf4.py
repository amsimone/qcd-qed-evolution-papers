#!/usr/bin/env python3
"""Evaluate the CF4-stripped polarized four-loop splitting function."""
import argparse
import mpmath as mp
from lux_polarized_numeric import ROOT, PolarizedEvaluator

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('x',nargs='+',help='Decimal strings strictly between zero and one')
    parser.add_argument('--digits',type=int,default=35)
    args=parser.parse_args()
    evaluator=PolarizedEvaluator(ROOT/'build/lux-polarized-numeric-b-v1')
    for x in args.x:print(x,mp.nstr(evaluator(x),args.digits))
