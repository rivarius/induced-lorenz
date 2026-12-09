"""Disparo periódico con sección x=y, cerca de las dos bifurcaciones de Hopf."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import root

def f(u, r):
    x, y, z = u
    return np.array([10*(y-x), x*(r-z)-y, (z+1)*(x*y-0.1*z)])

def jac(u, r):
    x, y, z = u
    return np.array([[-10., 10., 0.], [r-z, -1., -x],
                     [(z+1)*y, (z+1)*x, x*y-0.1*(2*z+1)]])

def x0(a, r, dz):
    x = np.sqrt(0.1*(r-1)) + a
    return np.array([x, x, r-1+dz])

def shooting(par, a):
    r, period, dz = par
    u0 = x0(a, r, dz)
    sol = solve_ivp(lambda t, u: f(u,r), [0,period], u0, method='DOP853',
                    rtol=2e-13, atol=2e-14, max_step=period/48)
    return (sol.y[:,-1]-u0)/a

def verify(a, par, resolution):
    r, period, dz = par
    u0 = x0(a, r, dz)
    def augmented(t, state):
        u = state[:3]
        v = state[3:12].reshape(3,3)
        J = jac(u, r)
        return np.r_[f(u, r), (J @ v).ravel(), np.trace(J)]
    sol = solve_ivp(augmented,[0,period],np.r_[u0,np.eye(3).ravel(),0.0],method="DOP853",
                    rtol=2e-13,atol=2e-14,max_step=period/resolution,dense_output=True)
    end = sol.y[:,-1]
    M = end[3:12].reshape(3,3)
    multipliers = np.sort(np.linalg.eigvals(M).real)
    assert np.max(np.abs(np.linalg.eigvals(M).imag)) < 1e-10
    assert abs(np.linalg.det(M)/np.exp(end[-1])-1) < 1e-8
    closure = np.linalg.norm(end[:3]-u0, np.inf)
    points = sol.sol(np.linspace(0,period,1001))
    dx = points[1] - points[0]
    assert np.sum((dx[:-1] < 0) & (dx[1:] >= 0)) == 1
    assert dz > 0 and closure < 1e-9
    assert multipliers[0] < 1 < multipliers[2] and abs(multipliers[1]-1) < 1e-8
    return np.r_[r, a, period, dz, multipliers, closure]

def run():
    print("r,a,T,dz,mu_s,mu_t,mu_u,residuo")
    for rh in [40-10*np.sqrt(3),40+10*np.sqrt(3)]:
        omega = np.sqrt(0.1*rh*(10+rh))
        slope = omega**2/(10*np.sqrt(0.1*(rh-1)))
        par = [rh,2*np.pi/omega,slope]
        for a in [0.05,0.10,0.20,0.30,0.40]:
            guess = [par[0],par[1],a*par[2]]
            solution = root(shooting, guess, args=(a,), tol=1e-11)
            if np.max(np.abs(solution.fun)) > 1e-9:
                raise ValueError(solution.message)
            r, period, dz = solution.x
            par = [r,period,dz/a]
            coarse = verify(a,solution.x,80)
            fine = verify(a,solution.x,160)
            assert max(abs(coarse[4:7]-fine[4:7])) < 1e-8
            print(",".join(f"{v:.13g}" for v in fine), flush=True)

if __name__ == "__main__":
    run()
