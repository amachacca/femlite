"""Cantilever CST examples; each response opens in a separate figure."""
import argparse
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from femlite import Model


def build(mode="plane_stress"):
    m = Model()
    nx, ny = 16, 6
    L, H, t = 2., .5, .02
    E, nu = 210e9, .3

    def node_id(i, j):
        return 1 + i + (nx+1)*j

    for j in range(ny+1):
        for i in range(nx+1):
            m.node(node_id(i,j), L*i/nx, H*j/ny)
        m.fix(node_id(0,j), 1, 1)
    tag = 1
    for j in range(ny):
        for i in range(nx):
            a,b = node_id(i,j),node_id(i+1,j)
            c,d = node_id(i+1,j+1),node_id(i,j+1)
            m.cst(tag,a,b,c,E,nu,t,mode=mode)
            m.cst(tag+1,a,c,d,E,nu,t,mode=mode)
            if i == nx-1:
                m.traction(tag,b,c,ty=-1e5)
            tag += 2
    return m


def report(m):
    print("Cholesky:",m.solver_used)
    print("Total applied force:", m.F.reshape(-1,2).sum(0))
    print("Total reactions:", m.R.reshape(-1,2).sum(0))
    print("Node | ux uy | Rx Ry | Fx Fy")
    for n in m.nodes:
        print(n, m.disp(n), m.reaction(n), m.nodal_force(n))
    print("Element | results")
    for e in m.elements:
        print(e, m.result(e))
    print("Total strain energy:", sum(m.result(e)["energy"] for e in m.elements))


def main():
    p=argparse.ArgumentParser()
    p.add_argument("--mode", choices=["plane_stress","plane_strain"], default="plane_stress")
    p.add_argument("--no-show", action="store_true")
    p.add_argument("--output", type=Path)
    args=p.parse_args()
    m=build(args.mode)
    m.solve()
    report(m)
    figs=m.plot_all(scale=150, show=False)
    if args.output:
        args.output.mkdir(parents=True, exist_ok=True)
        for name,(fig,_) in figs.items():
            fig.savefig(args.output/f"{name}.png",dpi=130)
    if not args.no_show:
        m.show()
    else:
        plt.close("all")


if __name__ == "__main__":
    main()
