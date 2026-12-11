#!/usr/bin/env python3
"""Self-contained exact-arithmetic sign certificates for two BSD rank-three fibres.

No downloads or third-party dependencies. Python standard library only.
The signs are of f_E(i*y)=sum_{n>=1} a_n exp(-2*pi*n*y).
Arithmetic:
  * a_p=p+1-#E(F_p) for good odd p;
  * for multiplicative odd p, a_p=p-#affine points on the nodal cubic;
  * a_2=0 because the two displayed curves have additive reduction at 2;
  * Hecke multiplicativity and prime-power recurrences.
Analytic error: Deligne bound |a_n| <= d(n)*sqrt(n) <=2*n;
  rigorous rational bracket for pi (Machin arctangent),
  exp(-x) (alternating Taylor), fixed-point Horner and explicit tail bound.
"""
from fractions import Fraction as Q

MAX_N = 14000
SCALE = 10**36


def smallest_prime_factor(limit):
    f = list(range(limit + 1))
    for p in range(2, int(limit ** .5) + 1):
        if f[p] == p:
            for j in range(p * p, limit + 1, p):
                if f[j] == j:
                    f[j] = p
    return f


def exact_ap(p, B, discriminant):
    if p == 2:
        assert discriminant % 2 == 0 and B % 2 == 1
        return 0
    sq = {k * k % p for k in range(p)}
    affine = 0
    for x in range(p):
        v = (x*x*x - 28*x + B) % p
        affine += (1 if v == 0 else (2 if v in sq else 0))
    # For good p, a_p = p - #affine E(F_p).
    # For nodal p (v_p(Delta)=1), the same count gives a_p=+/-1.
    return p - affine


def coefficients(t,limit=MAX_N):
    B=t*t-48
    Delta=-16*(4*(-28)**3+27*B*B)
    spf=smallest_prime_factor(limit)
    primes=[i for i in range(2,limit+1) if spf[i]==i]
    ap={p: exact_ap(p,B,Delta) for p in primes}
    # The odd bad primes have v_p(Delta)=1; this model is minimal there.
    for p in primes:
        if p>2 and Delta%p==0:
            assert Delta%(p*p)!=0 and abs(ap[p])==1
    out=[0]*(limit+1)
    out[1]=1
    for n in range(2,limit+1):
        p=spf[n]
        k=n; exponent=0
        while k%p==0:
            exponent+=1; k//=p
        if exponent==1:
            pp=ap[p]
        else:
            prev2=1;prev1=ap[p]
            for i in range(2,exponent+1):
                # additive a_2=0 and mult bad prime recursion a_{p^k}=a_p^k
                pp=ap[p]*prev1-(p*prev2 if Delta%p!=0 else 0)
                prev2,prev1=prev1,pp
            pp=prev1
        out[n]=pp*out[k]
    return out, Delta, ap


def atan_bracket(den,terms):
    assert terms%2==0
    terms_list=[Q((-1)**j,(2*j+1)*den**(2*j+1)) for j in range(terms+1)]
    a=sum(terms_list[:terms],Q(0))
    return a,a+terms_list[terms]

lo5,hi5=atan_bracket(5,16)
lo239,hi239=atan_bracket(239,8)
PI_LOW=16*lo5-4*hi239
PI_HIGH=16*hi5-4*lo239
assert PI_LOW<PI_HIGH


def exp_neg_partial(x,m):
    term=Q(1);value=term
    for j in range(1,m+1):
        term *= -x/j
        value+=term
    return value


def rational_bracket_exp_neg_pi(y):
    a,b=2*PI_LOW*y,2*PI_HIGH*y
    assert Q(0)<a<b<Q(1)
    # For 0<x<1: odd Taylor truncations lie BELOW exp(-x), even ABOVE.
    return exp_neg_partial(b,39),exp_neg_partial(a,40)


def sign_certificate(co, y):
    qlo,qhi=rational_bracket_exp_neg_pi(y)
    qi=qlo.numerator*SCALE//qlo.denominator
    q0=Q(qi,SCALE)
    assert 0<q0<=qlo<=qhi<1
    # Fixed-point Horner for sum_{n=1}^MAX_N a_n q0^n.
    v=co[MAX_N]*SCALE
    for n in range(MAX_N-1,0,-1):
        v=v*qi//SCALE+co[n]*SCALE
    v=v*qi//SCALE
    approx=Q(v,SCALE)
    # At most one unit of fixed-point precision per multiply, plus
    # the perturbation from q0 to qtrue.
    round_bound=Q(MAX_N,SCALE)/(1-q0)
    perturb_bound=2*(qhi-q0)*(1+qhi)/(1-qhi)**3
    qbar=Q((qhi.numerator*10**6+qhi.denominator-1)//qhi.denominator,10**6)
    assert qhi<=qbar<1
    tail_bound=2*qbar**(MAX_N+1)*(Q(MAX_N+1)/(1-qbar)+qbar/(1-qbar)**2)
    total=round_bound+perturb_bound+tail_bound
    assert abs(approx)>total
    return (1 if approx>0 else -1),approx,total


def dec(x, digits=14):
    n=x.numerator*10**digits//x.denominator
    return ('-' if n<0 else '')+str(abs(n)//10**digits)+'.'+str(abs(n)%10**digits).zfill(digits)


def main():
    for t, tests in [(7,[500,400,10]),(13,[500,10])]:
        co,disc,ap=coefficients(t)
        print('t=',t,'Delta=',disc,'odd bad a_p=',[(p,ap[p]) for p in ap if p>2 and disc%p==0])
        for denom in tests:
            s,v,err=sign_certificate(co,Q(1,denom))
            print('  y=1/%d sign=%+d  value=%s  exact_error_bounded_by<%.4e' % (denom,s,dec(v),float(err)))
    print('Machin pi bracket width:',float(PI_HIGH-PI_LOW))
    print('All interval comparisons passed.')

if __name__=='__main__': main()
