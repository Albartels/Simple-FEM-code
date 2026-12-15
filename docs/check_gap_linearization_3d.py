# Numerical check (finite differences) of the 3D gap linearization in
# docs/contact_3d_surface_to_surface.md, section 5.3 (K3 = closed form).
import numpy as np
rng=np.random.default_rng(1)
def N(xi,eta): return 0.25*np.array([(1-xi)*(1-eta),(1+xi)*(1-eta),(1+xi)*(1+eta),(1-xi)*(1+eta)])
def dN(xi,eta): return 0.25*np.array([[-(1-eta),(1-eta),(1+eta),-(1+eta)],[-(1-xi),-(1+xi),(1+xi),(1-xi)]])
def proj(xs,Xm):
    z=np.zeros(2)
    for _ in range(50):
        a=dN(*z)@Xm; r=xs-N(*z)@Xm
        d2=np.zeros((2,2,3)); d2[0,1]=d2[1,0]=0.25*np.array([1,-1,1,-1])@Xm
        J=np.array([[a[i]@a[j]-r@d2[i,j] for j in range(2)] for i in range(2)])
        z=z+np.linalg.solve(J,a@r)
    return z
def gN(q):
    xs=q[:3]; Xm=q[3:].reshape(4,3); z=proj(xs,Xm); a=dN(*z)@Xm
    n=np.cross(a[0],a[1]); n/=np.linalg.norm(n); return (xs-N(*z)@Xm)@n
Xm=np.array([[0,0,0],[1,0,0.],[1,1,0.3],[0,1,-0.1]])+0.05*rng.standard_normal((4,3))
q=np.concatenate([[0.4,0.55,-0.08],Xm.ravel()])
h=1e-4; n_=len(q); H=np.zeros((n_,n_))
for i in range(n_):
  for j in range(n_):
    e=np.eye(n_); H[i,j]=(gN(q+h*e[i]+h*e[j])-gN(q+h*e[i]-h*e[j])-gN(q-h*e[i]+h*e[j])+gN(q-h*e[i]-h*e[j]))/(4*h*h)
xs=q[:3]; z=proj(xs,Xm); Nv=N(*z); D=dN(*z); a=D@Xm
n=np.cross(a[0],a[1]); n/=np.linalg.norm(n); g=(xs-Nv@Xm)@n
m=a@a.T; mi=np.linalg.inv(m); x12=0.25*np.array([1,-1,1,-1])@Xm
hh=np.zeros((2,2)); hh[0,1]=hh[1,0]=x12@n
A=m-g*hh; Ai=np.linalg.inv(A)
# operators on q (15 dofs): Nn = d g, T_a = (dx_s - dx_m).a_a, Na = n.dx_{m,a}
def blk(vs,vm): return np.concatenate([vs]+[c*vm for c in vm_coef]) 
Nn=np.concatenate([n]+[-Nv[k]*n for k in range(4)])
T=[np.concatenate([a[al]]+[-Nv[k]*a[al] for k in range(4)]) for al in range(2)]
Na=[np.concatenate([np.zeros(3)]+[D[al,k]*n for k in range(4)]) for al in range(2)]
dxi=[sum(Ai[al,be]*(T[be]+g*Na[be]) for be in range(2)) for al in range(2)]
for sgn in (+1,-1):
  K=-sum(np.outer(Na[al],dxi[al])+np.outer(dxi[al],Na[al]) for al in range(2)) \
    +sgn*sum(hh[al,be]*np.outer(dxi[al],dxi[be]) for al in range(2) for be in range(2)) \
    +g*sum(mi[al,be]*np.outer(Na[al],Na[be]) for al in range(2) for be in range(2))
  print(sgn, np.abs(K-H).max(), np.abs(H).max())
print('h-step check')
for hs in (1e-3,3e-4):
  pass
# variants
def Kvar(Mlast, curv):
  return -sum(np.outer(Na[al],dxi[al])+np.outer(dxi[al],Na[al]) for al in range(2)) \
    +curv*sum(hh[al,be]*np.outer(dxi[al],dxi[be]) for al in range(2) for be in range(2)) \
    +g*sum(Mlast[al,be]*np.outer(Na[al],Na[be]) for al in range(2) for be in range(2))
print('A^-1 last, -h:',np.abs(Kvar(Ai,-1)-H).max())
# exact expansion from derivation
dxs=lambda al: T[al]  # placeholder
K2=-sum(np.outer(Na[al],dxi[al]) for al in range(2))
dn=[None]
# Dn_b coefficient: Δn = -m^{ab}(Na_a(Δ) + h_ag Δξ^g) a_b ; (δx_s-δx_m)·a_b = T_b(δ)
for al in range(2):
  for be in range(2):
    c=mi[al,be]
    K2-= c*np.outer(T[be], Na[al]+sum(hh[al,ga]*dxi[ga] for ga in range(2)))
K2=0.5*(K2+K2.T)
print('exact deriv (sym):',np.abs(K2-H).max())
K0=-sum(np.outer(Na[al],dxi[al]) for al in range(2))
for al in range(2):
  for be in range(2):
    K0-= mi[al,be]*np.outer(T[be], Na[al]+sum(hh[al,ga]*dxi[ga] for ga in range(2)))
print('unsym asym:',np.abs(K0-K0.T).max(),' err',np.abs(K0-H).max())
mh=mi@hh; hmh=hh@mi@hh
K3=np.zeros_like(H)
for al in range(2):
  for ga in range(2):
    c=(1.0 if al==ga else 0.0)-g*mh[al,ga]
    K3-= c*(np.outer(dxi[ga],Na[al])+np.outer(Na[al],dxi[ga]))
    K3-= (hh[al,ga]-g*hmh[al,ga])*np.outer(dxi[al],dxi[ga])
    K3+= g*mi[al,ga]*np.outer(Na[al],Na[ga])
print('sym closed form err:',np.abs(K3-H).max())
