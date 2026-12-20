"""Generate the unpolarized benchmark figures from the ancillary data."""
import csv
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent
GLUON = ROOT / '01-four-loop-gluon'
MATRIX = ROOT / '02-mixed-three-loop-matrix'
plt.rcParams.update({'font.family':'serif','mathtext.fontset':'cm','font.size':11,
                     'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
colours = ['#135a93','#bd4a21','#218263','#6a4197']


def panels():
    fig, axes = plt.subplots(1,2,figsize=(8.0,3.1),layout='constrained')
    for ax in axes:
        ax.axhline(0, color='0.5', lw=.6)
        ax.set_xscale('log')
        ax.set_xlabel('$x$')
        ax.grid(axis='y',alpha=.18)
    return fig, axes


def slopes():
    data = json.loads((GLUON/'anc/gg-refit.json').read_text())['slope_benchmark']['results']
    rows = []
    for x, entry in data.items():
        a, b = entry['A'], entry['B']
        rows.append([float(x), a['gq_only_shift'], a['gg_only_shift'], b['gg_only_shift'],
                     (a['combined_shift']+b['combined_shift'])/2])
    with (GLUON/'anc/refit-shifts.csv').open('w',newline='') as stream:
        writer = csv.writer(stream,lineterminator='\n')
        writer.writerow(['x','gq','gg_A','gg_B','combined_mean'])
        writer.writerows(rows)
    x,*series = np.array(rows).T
    fig, axes = panels()
    for ax, bounds in zip(axes,[(.0001,.001),(.003,.1)]):
        include = (x>=bounds[0]) & (x<=bounds[1])
        for i,(values,label) in enumerate(zip(series,['$gq$','$gg$ A','$gg$ B','mean sum'])):
            ax.plot(x[include],1.e6*values[include],color=colours[i],label=label,
                    marker='os^D'[i],ms=4,lw=1.2,ls=['-','--','-.',':'][i])
    axes[0].set_ylabel(r'$10^6\,\delta(x\,dg/d\ln\mu^2)$')
    axes[0].legend(frameon=False,fontsize=9,loc='lower right')
    fig.savefig(GLUON/'refit-shifts.pdf')


def evolution():
    data = json.loads((MATRIX/'anc/evaluator/results/xspace_benchmark.json').read_text())['800']
    x = np.array(data['x'])
    fig, axes = panels()
    for i,(index,label) in enumerate([(6,r'$\gamma$'),(5,'$g$'),(0,'$u^+$'),(1,'$d^+$')]):
        ax = axes[i//2]
        ax.plot(x,1.e6*np.array(data['delta_xf'][index]),label=label,color=colours[i],
                lw=1.65,ls='--' if i%2 else '-')
        ax.legend(frameon=False)
    axes[0].set_ylabel(r'$10^6\,x(f_{\rm mixed}-f_{\rm base})$')
    fig.savefig(MATRIX/'evolution.pdf')


def fitted():
    path = MATRIX/'anc/evaluator/results/fitted_benchmark.csv'
    data = np.genfromtxt(path, delimiter=',', names=True)
    fig, axes = plt.subplots(2, 2, figsize=(6.8, 3.9), sharex=True, layout='constrained')
    channels = [('photon', r'$\gamma$'), ('g', '$g$'), ('u', '$u^+$'), ('d', '$d^+$')]
    for index, (ax, (key, label)) in enumerate(zip(axes.flat, channels)):
        ax.set_xscale('log')
        ax.axhline(0, color='0.5', lw=.6)
        ax.grid(axis='y', alpha=.18)
        ax.plot(data['x'], 1e6*data[key], color=colours[index], lw=1.35,
                marker='os^D'[index], ms=2.4, label=label)
        ax.legend(frameon=False, handlelength=1.3)
    for ax in axes[-1]:
        ax.set_xlabel('$x$')
    fig.supylabel(r'$10^6\,\delta[d(xf_i)/d\ln Q^2]$', fontsize=11)
    fig.savefig(MATRIX/'fitted-slopes.pdf')
    plt.close(fig)


if __name__ == '__main__':
    slopes()
    evolution()
    fitted()
