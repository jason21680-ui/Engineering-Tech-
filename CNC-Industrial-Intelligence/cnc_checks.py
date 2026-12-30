"""Jason Northrup's CNC framework | offline examples only. Run python cnc_checks.py"""
from math import isfinite, hypot, exp, isclose, sin

def evaluate(delta_mm, limit_mm, valid, previous_mm=None):
    """One signed measurement channel. Keep histories separate by tool, axis and setup."""
    if (valid is not True or not all(map(isfinite, (delta_mm, limit_mm)))
            or limit_mm <= 0 or (previous_mm is not None and not isfinite(previous_mm))):
        return 'invalid', None
    if abs(delta_mm) > limit_mm:
        return 'review', None
    return 'within', delta_mm if previous_mm is None else .7*previous_mm+.3*delta_mm

def tooth_feed(feed_mm_min, rpm, teeth):
    if rpm <= 0 or teeth <= 0 or feed_mm_min < 0:
        raise ValueError("Invalid milling inputs")
    return feed_mm_min/(rpm*teeth)

def sagitta(feed_mm_min, radius_mm, hz):
    # Constant circular speed, minor arc. Stable equivalent of R*(1-cos(angle/2)).
    angle = feed_mm_min/60/hz/radius_mm
    if not 0 <= angle <= 3.141592653589793 or min(radius_mm,hz)<=0:
        raise ValueError("Invalid arc")
    return 2*radius_mm*sin(angle/4)**2

def energy(x):
    return (1-exp(-x))**2-1  # dimensionless Morse curve

def check(name, ok):
    if not ok:
        raise AssertionError(name)
    print('PASS', name)

if __name__ == '__main__':
    check('zero',evaluate(0,.01,True)==('within',0))
    check('missed trigger',evaluate(0,.01,False)==('invalid',None))
    check('bad limit',evaluate(0,0,True)==('invalid',None))
    check('bad data',evaluate(float('nan'),.01,True)==('invalid',None))
    check('boundary',evaluate(-.01,.01,True)==('within',-.01))
    check('raw alarm before smoothing',evaluate(.011,.01,True,0)==('review',None))
    check('signed trend',isclose(evaluate(-.005,.01,True,0)[1],-.0015))
    check('vector mm',isclose(hypot(.003,.004,0),.005))
    check('tooth feed',isclose(tooth_feed(1200,6000,4),.05))
    check('chord mm',isclose(sagitta(1200,10,100),.0005,rel_tol=1e-5))
    h=1e-6
    x=.4
    check('restoring force',isclose(-(energy(x+h)-energy(x-h))/(2*h),2*(exp(-2*x)-exp(-x)),rel_tol=1e-8))
    check('force units example',1500*.2*.1==30)
