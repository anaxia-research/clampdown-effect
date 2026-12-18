# Rigorous-style upper bound for T(X) = int_X^inf U(u) w(u) du, w=(1+log u)/(u^2 log^2 u)
from mpmath import mp, mpf, log, sqrt, exp, pi, zeta
mp.dps = 40
X1 = mpf(2)**42*32
E19 = mpf(10)**19
B = mpf('2.169e25')
def sqrt_part(c,a,b,n=4000):
    # c * int_a^b (1+L)/(L^2) u^{-3/2} du, upper bound via left endpoints of (1+L)/L^2 (decreasing) on geometric grid
    tot=mpf(0); r=(b/a)**(mpf(1)/n); u=a
    for i in range(n):
        v=u*r; L=log(u); tot+= (1+L)/L**2 * 2*(u**-0.5 - v**-0.5); u=v
    return c*tot
def schoen(a,b):
    F=lambda u: -2*(3+log(u))/sqrt(u)
    return (F(b)-F(a))/(8*pi)
G=lambda u: log(log(u)) - 1/log(u)
tab=[(50,100,'1.11990e-9'),(100,200,'2.45299e-12'),(200,300,'2.18154e-12'),(300,400,'2.09022e-12'),(400,500,'2.03981e-12'),
     (500,600,'1.99986e-12'),(600,700,'1.98894e-12'),(700,800,'1.97643e-12'),(800,900,'1.96710e-12'),(900,1000,'1.95987e-12'),
     (1000,1500,'1.94751e-12'),(1500,2000,'1.93677e-12'),(2000,2500,'1.92279e-12'),(2500,3000,'9.06304e-13')]
def T(X):
    t1 = sqrt_part(mpf('1.95'), X, E19)
    t2 = schoen(E19, B)
    t3 = mpf(0)
    for b,b2,e in tab:
        lo=max(exp(b),B); hi=exp(b2)
        if hi<=lo: continue
        t3 += mpf(e)*(G(hi)-G(lo)) + sqrt_part(mpf('1.4262'), lo, hi, 200)
    L=mpf(3000); A1=mpf('1.3504e-9')
    t4 = A1*(1/L+1/(2*L**2))
    return t1,t2,t3,t4
lz=log(zeta(26))
print("log zeta(26) =", lz)
x0=mpf(29996208012611)
for X in [X1, mpf('1e14'), x0]:
    t=T(X); s=sum(t)+mpf('1e-13')
    print("X=%s parts=%s total=%s margin=%s"%(mp.nstr(X,6),[mp.nstr(v,5) for v in t],mp.nstr(s,8),mp.nstr(lz-s,5)))
