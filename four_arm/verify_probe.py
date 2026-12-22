#!/usr/bin/env python3
"""Model checks for a proposed four-arm hydrolysis probe. Python 3.9+, standard library only.

Run python verify_probe.py to reproduce the results, or add --csv to write the
model tables next to this script. These data are predictions, not measurements.
"""
from fractions import Fraction as R
from math import comb, exp, isclose
import random
from pathlib import Path
import csv
import argparse

A=[(R(1,2),R(3,10)),(R(1,2),R(7,10))]
B=[(R(1,8),R(1,10)),(R(3,4),R(1,2)),(R(1,8),R(9,10))]
# An alternative distribution with the exact same 5 fractions as B.
C=[(R(n,10000),R(i,4)) for i,n in enumerate((416,1536,6096,1536,416))]
W=(9,-12,13,-12,9)

def profile(mixture,n=4):
    """List of (weight, conditional per-arm cleavage probability) -> mole fractions."""
    assert isclose(float(sum(w for w,p in mixture)),1,abs_tol=1e-12)
    assert all(0<=p<=1 and w>=0 for w,p in mixture)
    return [sum(w*comb(n,j)*p**j*(1-p)**(n-j) for w,p in mixture)
            for j in range(n+1)]

def outside(mix):
    return sum(w for w,p in mix if p<.25 or p>.75)

def score(f):
    """Unclipped ideal score. Use fractions, not raw MS signals or percentages."""
    if len(f)!=5 or any(v<0 for v in f) or not isclose(float(sum(f)),1,abs_tol=1e-10):
        raise ValueError("Need five nonnegative fractions summing to one.")
    return sum(c*x for c,x in zip(W,f))/9

def tv_bound(f,delta):
    """Assumes an independently justified total variation bound from the ideal model."""
    if not 0<=delta<=1: raise ValueError("delta must be in [0,1]")
    s=score(f)-25*delta/9
    if s>1+1e-10: raise ValueError("incompatible with ideal model and stated error")
    return max(0,s)

def calibrated_bound(f,upper_inside,upper_all,error):
    """Assumes independent, valid envelopes on the actual conditional score."""
    if not upper_inside<upper_all or error<0: raise ValueError("invalid calibration")
    lo=score(f)-error
    if lo>upper_all+1e-10: raise ValueError("score inconsistent with stated upper bound")
    return max(0,(lo-upper_inside)/(upper_all-upper_inside))

def kinetic(t,gamma):
    """Uniformization for a five-state cleavage chain, rates (4-j)(1+gamma*j).
    Illustrative sensitivity test only. Time units set initial per-tip rate to one.
    """
    if not (0<=t<=5 and 0<=gamma<=.30): raise ValueError("outside test range")
    rates=[(4-j)*(1+gamma*j) for j in range(5)]
    top=max(rates)
    a=[r/top for r in rates]
    v=[1.,0.,0.,0.,0.]
    weight=exp(-top*t)
    out=[weight,0.,0.,0.,0.]
    for i in range(1,120):
        v=[v[j]*(1-a[j])+(a[j-1]*v[j-1] if j else 0.) for j in range(5)]
        weight*=top*t/i
        out=[x+weight*z for x,z in zip(out,v)]
    assert abs(sum(out)-1)<2e-13
    return out

def at_mean(mu,gamma):
    lo,hi=0.,5.
    assert 0<mu<sum(j*x for j,x in enumerate(kinetic(hi,gamma)))/4
    for _ in range(56):
        t=(lo+hi)/2
        f=kinetic(t,gamma)
        if sum(j*x for j,x in enumerate(f))/4<mu: lo=t
        else: hi=t
    return t,f

def randomized():
    rng=random.Random(20261222)
    for n in range(10000):
        weights=[rng.expovariate(1.) for _ in range(rng.randint(1,9))]
        tot=sum(weights)
        mix=[(w/tot,rng.random()) for w in weights]
        f=profile(mix)
        s=score(f)
        q=outside(mix)
        assert max(0.,s)<=q+2e-13
        # Bounded disturbance of the five fractions.
        distorted=f[:]
        i,j=rng.sample(range(5),2)
        moved=rng.random()*min(.05,distorted[i])
        distorted[i]-=moved
        distorted[j]+=moved
        assert tv_bound(distorted,moved)<=q+2e-13
    print("10,000 random mixtures with and without bounded error passed.")

def write_csv(name,header,rows):
    with Path(__file__).with_name(name).open('w',newline='',encoding='utf-8') as f:
        writer=csv.writer(f)
        writer.writerow(header)
        writer.writerows(rows)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--csv',action='store_true',help="regenerate the two simulation CSVs")
    args=parser.parse_args()
    for n in (1,2,3):
        assert profile(A,n)==profile(B,n)
    assert profile(A)!=profile(B)==profile(C)
    assert score(profile(A))==R(-192,10000)
    assert score(profile(B))==outside(C)==R(832,10000)
    assert outside(A)==0 and outside(B)==R(1,4)
    assert tv_bound(profile(B),R(1,100))==R(832,10000)-R(1,36)
    assert calibrated_bound(profile(B),0,R(13,9),0)==R(576,10000)
    for i in range(1001):
        p=R(i,1000)
        z=(2*p-1)**2
        s=score(profile([(1,p)]))
        assert s==(4*z*z-z)/3 and s<=int(p<R(1,4) or p>R(3,4))
    print("Exact mixture, sharpness, calibration and 1,001 rational grid checks passed.")
    header=['f0','f1','f2','f3','f4']
    rows=[]
    for name,mix in zip('ABC',(A,B,C)):
        f=profile(mix)
        s=score(f)
        print(name,'fractions',list(map(float,f)),'outside',float(outside(mix)),
              'lower bound',float(max(0,s)))
        rows.append([name,*map(float,f),float(outside(mix)),float(s),float(max(0,s))])
    print('B lower bound at TV <= 0.01:',float(tv_bound(profile(B),R(1,100))))
    randomized()
    kinetics=[]
    for g in (0,.05,.10,.20):
        for mu in (.10,.25,.30,.50,.70,.75,.90):
            t,f=at_mean(mu,g)
            s=score(f)
            if g==0: assert max(abs(x-y) for x,y in zip(f,profile([(1.,mu)])))<1e-12
            if g==.10 and mu==.70:
                assert abs(s-.01082616958817)<1e-11
                print('Single history with coupled tips at mean 0.70:',
                      'time',round(t,9),'spurious ideal score',round(s,9))
            kinetics.append([g,mu,t,*f,s])
    if args.csv:
        write_csv('ideal_mixtures.csv',['case',*header,'true_outside','raw_score','lower_bound'],rows)
        write_csv('kinetic_stress.csv',['gamma','mean_per_tip','dimensionless_time',*header,'raw_score'],kinetics)

if __name__=='__main__':
    main()
