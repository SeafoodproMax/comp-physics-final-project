import os
import math
import matplotlib.pyplot as plt
import numpy as np


PROB1_DIR = "../data/prob1"
PROB2_RAW = "../data/prob2/raw_data"
PROB2_PLOT = "../data/prob2/plot"

os.makedirs(PROB1_DIR, exist_ok=True)
os.makedirs(PROB2_RAW, exist_ok=True)
os.makedirs(PROB2_PLOT, exist_ok=True)

class Problem_1:
    def __init__(self,nx):
        self.nx=nx
        self.xmax=1.0
        self.dx=self.xmax*(1.0/float(nx))
        self.phil=0.0
        self.phir=0.0

        self.rho=[0.0]*(nx+1)
        self.amat=[0.0]*(nx)
        self.bmat=[0.0]*(nx+1)
        self.cmat=[0.0]*(nx)
        self.dmat=[0.0]*(nx+1)
        self.xmat=[0.0]*(nx+1) # corresponds to phi

    def solve(self):
        for ix in range(0,self.nx+1):
            self.rho[ix]=1.0

        #Setting up the tri-diagonal matrix components for 1D Poisson
        self.dmat[00]=1.0
        self.dmat[self.nx]=1.0
        for ix in range(1,self.nx):
            self.dmat[ix]=-2.0

        self.bmat[0] = self.phil
        self.bmat[self.nx] = self.phir
        for ix in range(1,self.nx):
            self.bmat[ix] = -1.0*self.dx*self.dx

        self.amat[self.nx-1] = 0.0
        for ix in range(0,self.nx-1):
            self.amat[ix] = 1.0

        self.cmat[0] = 0.0
        for ix in range(1,self.nx-1):
            self.cmat[ix] = 1.0

        #forward elimination? Just 4lines:-)
        for i in range(1, self.nx+1):
            w = self.amat[i-1] / self.dmat[i-1]
            self.dmat[i] = self.dmat[i] - w * self.cmat[i-1]
            self.bmat[i] = self.bmat[i] - w * self.bmat[i-1]
        #back substitution?   Just 4lines:-)
        self.xmat[self.nx] = self.bmat[self.nx] / self.dmat[self.nx]
        for i in range(self.nx-1, -1, -1):
            self.xmat[i] = (self.bmat[i] - self.cmat[i] * self.xmat[i+1]) / self.dmat[i]
        #you can use "for ix in range(self.nx-1,0,-1):" which moves backwards by "-1"


        with open(f"{PROB1_DIR}/phi_nx{self.nx}.dat", "w") as f:
            for ix in range(0,self.nx+1):
                f.write("{:.7f} {:.7f}\n".format(ix*self.dx,self.xmat[ix]))

    def plot(self):
        x = [i*self.dx for i in range(self.nx+1)]
        plt.plot(x, self.xmat, marker='o', linestyle='-', color='red')
        plt.xlabel('x')
        plt.ylabel('phi')
        plt.title('1D Poisson Equation Solution using Gaussian Elimination')
        plt.show()

    def error(self):
        nx = self.nx
        dx = self.dx
        phi_num = self.xmat

        err_max = 0.0
        err_l2 = 0.0

        for i in range(nx + 1):
            x = i * dx
            phi_exact = 0.5 * x * (1.0 - x)
            diff = abs(phi_num[i] - phi_exact)

            err_max = max(err_max, diff)
            err_l2 += diff * diff

        err_l2 = (err_l2 / (nx + 1)) ** 0.5

        return err_max, err_l2

class Problem_2:
    def __init__(self, nx=100, xmax=2.0, dt=0.0004, kt=20):
        self.nx = nx
        self.xmax = xmax
        self.dt = dt
        self.kt = kt
        self.dx = xmax / nx
        self.uu = None
        self.ww = None
        self.snapshots = {}

    def setup(self):
        self.uu = np.zeros(self.nx + 1)
        self.ww = np.zeros(self.nx + 1)
        for ix in range(self.nx + 1):
            xx = ix * self.dx
            self.uu[ix] = math.cos(math.pi * xx)
        self.uu[self.nx] = self.uu[0]

    def step(self, nu):
        coef_conv = self.dt / (2.0 * self.dx)
        coef_diff = nu * self.dt / (self.dx * self.dx)
        for j in range(self.nx):
            jm = (j - 1) % self.nx
            jp = (j + 1) % self.nx
            conv = self.uu[j] * (self.uu[jp] - self.uu[jm])
            diff = (self.uu[jp] - 2.0 * self.uu[j] + self.uu[jm])
            self.ww[j] = self.uu[j] - coef_conv * conv + coef_diff * diff
        self.ww[self.nx] = self.ww[0]
        self.uu[:] = self.ww[:]

    def output(self, case_tag, it, out_dir="data"):
        with open(f"{PROB2_RAW}/case.{case_tag}.time.{it}.dat", "w") as f:
            for ix in range(self.nx + 1):
                xx = ix * self.dx
                f.write("{:.7f} {:.7f}\n".format(xx, self.uu[ix]))

    def run_case(self, nu, t_end, store_times=None, out_dir="data"):
        self.setup()
        nt = int(round(t_end / self.dt))
        case_tag = f"nu{nu:.0e}".replace("e-0", "e-").replace("e+0", "e+")
        if store_times is None:
            store_times = [0, int(0.04 / self.dt), int(0.08 / self.dt), nt]
        store_set = set(store_times)
        self.snapshots[(case_tag, 0)] = self.uu.copy()
        self.output(case_tag, 0, out_dir=out_dir)
        for it in range(1, nt + 1):
            self.step(nu)
            if it in store_set:
                self.snapshots[(case_tag, it)] = self.uu.copy()
            if (it % self.kt) == 0 or it == nt:
                self.output(case_tag, it, out_dir=out_dir)
        return case_tag, nt

    def plot_shock(self, nu, times):
        plt.figure()
        tag = f"nu{nu:.0e}".replace("e-0", "e-").replace("e+0", "e+")
        x = np.linspace(0, self.xmax, self.nx + 1)
        for t in times:
            u = self.snapshots[(tag, t)]
            plt.plot(x, u, label=f"t={t * self.dt:.2f}")
        plt.xlabel("x")
        plt.ylabel("u(x,t)")
        plt.legend()
        plt.title(f"Burgers shock, nu={nu}")
        plt.savefig(f"{PROB2_PLOT}/shock_nu1e-3.png", dpi=150)
        plt.show()

    def plot_compare(self, nu1, nu2, t1, t2):
        plt.figure()
        x = np.linspace(0, self.xmax, self.nx + 1)
        tag1 = f"nu{nu1:.0e}".replace("e-0", "e-").replace("e+0", "e+")
        tag2 = f"nu{nu2:.0e}".replace("e-0", "e-").replace("e+0", "e+")
        plt.plot(x, self.snapshots[(tag1, t1)], label=f"nu={nu1}")
        plt.plot(x, self.snapshots[(tag2, t2)], label=f"nu={nu2}")
        plt.xlabel("x")
        plt.ylabel("u(x,t)")
        plt.legend()
        plt.title("Effect of viscosity in Burgers equation")
        plt.savefig(f"{PROB2_PLOT}/compare_viscosity.png", dpi=150)
        plt.show()

    def run(self):
        tag1, nt1 = self.run_case(1.0e-3, 0.16)
        tag2, nt2 = self.run_case(1.0e-1, 0.32)
        times1 = [0, int(0.04 / self.dt), int(0.08 / self.dt), nt1]

        self.plot_shock(1.0e-3, times1)
        self.plot_compare(1.0e-3, 1.0e-1, nt1, nt2)

def main():
    # Run Problem_1
    data = [10, 100, 1000]
    for nx in data:
        p = Problem_1(nx)
        p.solve()
        err_inf, err_l2 = p.error()
        print(f"nx={nx:4d}  L_inf={err_inf:.3e}  L2={err_l2:.3e}")

    Problem_2().run()

if __name__ == "__main__":
    main()

