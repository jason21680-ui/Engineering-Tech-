#!/usr/bin/env python3
"""Exact checks for the six-arm tracer, revision 2. Python 3.9+ standard library.

Run python3 Six_Arm_Check.py. No data files, packages or network needed.
Calculations use rational arithmetic. Only the final display is rounded.
These results concern ideal independent arms and arbitrary total variation
(TV) perturbations of normalized fractions. They do not validate a reagent.
"""
from fractions import Fraction as F
from math import comb

def B(p):
    """Probability profile for six independent arms at per-arm probability p."""
    return [comb(6,j)*p**j*(1-p)**(6-j) for j in range(7)]

def mix(parts):
    """List of (tracer fraction, per-arm probability)."""
    assert sum(w for w,p in parts) == 1
    assert all(0 <= w <= 1 and 0 <= p <= 1 for w,p in parts)
    return [sum(w*B(p)[j] for w,p in parts) for j in range(7)]

def midpoint(f,g):
    return [(a+b)/2 for a,b in zip(f,g)]

def tv(f,g):
    return sum(abs(a-b) for a,b in zip(f,g))/2

def dot(f,g):
    return sum(a*b for a,b in zip(f,g))

def score_bound(f,weights,ceiling,delta):
    """Requires the ceiling to hold on ALL acceptable paths, including gaps."""
    assert min(weights)>=0 and max(weights)<=1 and delta>=0 and ceiling<1
    return max(F(0),(dot(f,weights)-ceiling-delta)/(1-ceiling))

# Tiny polynomial library with coefficients ordered from low to high.
def plus(*polys):
    ans=[F(0)]*max(map(len,polys))
    for poly in polys:
        for i,a in enumerate(poly):
            ans[i]+=a
    return ans

def scale(poly,k):
    return [k*a for a in poly]

def mul(*polys):
    result=[F(1)]
    for poly in polys:
        out=[F(0)]*(len(result)+len(poly)-1)
        for i,a in enumerate(result):
            for j,b in enumerate(poly):
                out[i+j]+=a*b
        result=out
    return result

def poly_value(poly,p):
    return sum(a*p**j for j,a in enumerate(poly))

def derivative(poly,p):
    return sum(j*a*p**(j-1) for j,a in enumerate(poly) if j)

def divide(poly,a):
    """Return quotient by (p-a) after checking remainder is exactly zero."""
    out=[poly[-1]]
    for c in poly[-2:0:-1]:
        out.append(c+a*out[-1])
    assert poly[0]+a*out[-1]==0
    return out[::-1]

def basis(j):
    return [F(0)]*j+[F(comb(6,j)*comb(6-j,i)*(-1)**i) for i in range(7-j)]

def polynomial(weights):
    return plus(*(scale(basis(j),coef) for j,coef in enumerate(weights)))

def as_pct(x):
    return f'{float(100*x):.9f}%'

def extremes():
    # Test 1. Target includes both endpoints. Off-target means p<1/4 or p>3/4.
    f=mix([(F(1,8),F(1,10)),(F(3,4),F(1,2)),(F(1,8),F(9,10))])
    w=[1,0,0,F(301,370),0,0,1]
    U=F(169,592)
    # H(B(p)) - U = 3*z*(4*z-1)*(58-11*z)/592, z=(2p-1)^2.
    z=[1,-4,4]
    expr=scale(mul(z,plus(scale(z,4),[-1]),plus([58],scale(z,-11))),F(3,592))
    assert polynomial(w)==plus([U],expr)
    # The expression is nonpositive throughout [1/4,3/4]. Outside, H <= 1.
    print('TEST 1. Hidden extremes')
    print('profile =',[float(x) for x in f])
    print('H(f) =',float(dot(f,w)),' U =',float(U))
    print('TV distance to an all-in-target mixture =',as_pct(dot(f,w)-U))
    for d in (F(3,100),F(6,100),dot(f,w)-U):
        a=F(33124,734375)-F(296,423)*d
        b=F(512,423)*d+F(18816,146875)
        weights=[a,b,1-2*a-2*b,b,a]
        g=mix([(m,F(i,4)) for i,m in enumerate(weights)])
        q=score_bound(f,w,U,d)
        # Matching feasible mixture proves exact optimality over a continuum.
        assert tv(f,g)==d and 2*a==q
        print('  radius',as_pct(d),'exact floor',as_pct(q),'=',q)
        if d==F(6,100):
            # A possible observation halfway between the nominal and alternate
            # profiles gives the smallest reportable floor at radius 3%.
            h=midpoint(f,g)
            assert tv(f,h)==tv(h,g)==d/2
            assert score_bound(h,w,U,d/2)==q
    assert score_bound(f,w,U,F(3,100))==F(106244,2203125)
    print('Worst report under a 3% reading shift and a 3% fit radius =',
          as_pct(score_bound(f,w,U,F(6,100))))

def bypass():
    # Test 2. The objective is the tracer fraction below 25%.
    # The same separation works for the two-sided [25%,75%] target here.
    f=mix([(F(1,10),F(1,20)),(F(9,10),F(11,20))])
    a=F(1,4)
    t=F(563281451,10**9)
    r=F(148362416,10**9)
    g=mix([(r,a),(1-r,t)])
    # H(f)=f0 + u*f3 + v*f4. Solve H(B(a))=H(B(t)), dH(B(t))/dt=0.
    diff=[x-y for x,y in zip(B(a),B(t))]
    deriv=[derivative(basis(j),t) for j in range(7)]
    det=diff[3]*deriv[4]-diff[4]*deriv[3]
    u=(diff[4]*deriv[0]-diff[0]*deriv[4])/det
    v=(diff[0]*deriv[3]-diff[3]*deriv[0])/det
    weights=[1,0,0,u,v,0,0]
    assert 0<u<1 and 0<v<1
    U=dot(weights,B(a))
    gap=plus([U],scale(polynomial(weights),-1))
    R=divide(divide(divide(gap,a),t),t)
    # U - H(B(p)) = (p-a)(p-t)^2 R(p).
    # Since p^j is in [0,1], R >= its constant plus all negative coefficients.
    assert R[0]+sum(min(c,0) for c in R[1:])>0
    lower=dot(weights,f)-U
    upper=tv(f,g)
    # Every acceptable mixture is at least 'lower' away by this score.
    # g is an explicit acceptable mixture at distance 'upper'.
    assert F('0.0486689267') < lower <= upper < F('0.0486689270')
    print('\nTEST 2. 10% bypass')
    print('u, v, ceiling =',*[float(x) for x in [u,v,U]])
    print('R (constant first) =',[float(x) for x in R])
    print('Distance to zero-bypass mixtures lies in',as_pct(lower),as_pct(upper))
    print('Critical radius lies in',as_pct(lower/2),as_pct(upper/2))
    # At 2% actual TV error and 2% fit radius, use 4% in the nominal score.
    worst=score_bound(f,weights,U,F(4,100))
    print('Floor at 2% shift plus 2% fit radius is at least',as_pct(worst))
    assert worst>F('0.0115')
    # At 3% the observed midpoint is compatible with either true process.
    midpoint_observed=midpoint(f,g)
    assert tv(f,midpoint_observed)==tv(g,midpoint_observed)==upper/2 < F('0.03')
    print('3% allowance admits a reading with zero floor. Midpoint profile:')
    print([round(float(x),10) for x in midpoint_observed])

if __name__=='__main__':
    extremes()
    bypass()
    print('\nAll exact checks passed.')
