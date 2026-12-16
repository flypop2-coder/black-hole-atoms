# SPDX-License-Identifier: Apache-2.0
"""检验黑洞原子允许交换邻居时的几个竞争过程。运行 python exchange.py。"""
import numpy as np
from scipy.optimize import brentq
from cold_model import (MU,TAU,params,levels,stationary,fg,response_cost,TAGS,spectrum,
                         best_scale,write_csv)


def trial(n, bias):
    _, k, _, _ = params(str(n))
    lv = levels(n,k)
    args = (MU,lv,0.,bias)
    x = stationary(str(n),args)
    return fg(x,*args)[0]+response_cost(lv,TAU), x, args


def pair_loss(b):
    return trial(2,b)[0] - .5 - trial(4,b)[0]


def redistribution(b):
    return 2*trial(3,b)[0] + trial(6,b)[0] - 3*trial(4,b)[0]


def compare(b):
    energies = [0.]
    rank_lo,rank_hi = 0.,np.inf
    rows = []
    for tag in TAGS[:-1]:
        n,k,_,_ = params(tag)
        energy,x,args = trial(n,b)
        energies.append(energy)
        lam = spectrum(x,args)[0][0]
        assert lam > 0
        c = k*(k+1)/2
        for j in range(19):
            if j == k:
                continue
            other = (MU,levels(n,j),0.,b)
            e = fg(x*best_scale(x,other),*other)[0]
            intersection = (energy-TAU*c-e)/(j*(j+1)/2-c)
            if j > k:
                rank_lo = max(rank_lo,intersection)
            else:
                rank_hi = min(rank_hi,intersection)
        rows.append(dict(b=b,N=n,k=k,energy=energy,curvature_min=lam))
    assert rank_lo < TAU < rank_hi
    print("b =",b, "common interval",rank_lo,rank_hi)
    for i, row in enumerate(rows,1):
        row["neighbor_cost_low"] = max([0.] + [(energies[i]-energies[j])/(j-i)
                                               for j in range(i+1,13)])
        row["neighbor_cost_high"] = min([(energies[j]-energies[i])/(i-j)
                                         for j in range(i)])
        row["has_interval"] = int(row["neighbor_cost_low"] < row["neighbor_cost_high"])
    print("N=4",rows[3])
    print("pair / redistribution",pair_loss(b),redistribution(b))
    return rows


if __name__ == "__main__":
    write_csv("exchange.csv",compare(2.)+compare(1.2))
    print("pair threshold",brentq(pair_loss,1.2,2.))
    print("redistribution threshold",brentq(redistribution,1.2,2.))
