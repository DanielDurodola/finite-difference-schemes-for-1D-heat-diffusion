from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from .parameters import HeatProblem
from .analytical import analytical_excess
from .solvers import solve_heat

def _save(fig, path):
    path=Path(path); path.parent.mkdir(parents=True,exist_ok=True)
    fig.tight_layout(); fig.savefig(path,dpi=180,bbox_inches="tight"); plt.close(fig)

def generate_figures(out):
    out=Path(out); figdir=out/"figures"; datadir=out/"data"
    p=HeatProblem(final_time=1000.0)
    x=np.linspace(0,p.length,101)
    fig,ax=plt.subplots(); ax.plot(x,p.amplitude*np.sin(np.pi*x/p.length))
    ax.set(xlabel="Position, x (m)",ylabel="Excess temperature, θ (K)",title="Initial temperature distribution")
    _save(fig,figdir/"01_initial_condition.png")

    x,t,u=solve_heat("crank_nicolson",p,101,0.5)
    fig,ax=plt.subplots()
    for idx in np.linspace(0,len(t)-1,6,dtype=int):
        ax.plot(x,u[idx],label=f"t = {t[idx]:.0f} s")
    ax.set(xlabel="Position, x (m)",ylabel="Excess temperature, θ (K)",title="Crank–Nicolson temperature evolution")
    ax.legend(); _save(fig,figdir/"02_temperature_evolution.png")

    fig,ax=plt.subplots()
    exact=analytical_excess(x,p.final_time,p.length,p.diffusivity,p.amplitude)
    for method in ("ftcs","btcs","crank_nicolson"):
        xx,tt,ss=solve_heat(method,p,101,0.5)
        ax.plot(xx,ss[-1],label=method.upper())
    ax.plot(x,exact,"k--",label="Analytical")
    ax.set(xlabel="Position, x (m)",ylabel="Excess temperature, θ (K)",title="Numerical and analytical solutions at final time")
    ax.legend(); _save(fig,figdir/"03_numerical_vs_analytical.png")

    fig,ax=plt.subplots()
    for method in ("ftcs","btcs","crank_nicolson"):
        xx,tt,ss=solve_heat(method,p,101,0.5)
        ax.plot(xx,ss[-1]-exact,label=method.upper())
    ax.set(xlabel="Position, x (m)",ylabel="Error, θ_num − θ_exact (K)",title="Final-time error distribution")
    ax.legend(); _save(fig,figdir/"04_error_distribution.png")

    conv=pd.read_csv(datadir/"convergence.csv")
    for study,num,title,xlabel,name in [
        ("spatial","dx_m","Spatial convergence (fixed time step)","Grid spacing, Δx (m)","05_spatial_convergence.png"),
        ("temporal","dt_s","Temporal convergence (semi-discrete reference)","Time step, Δt (s)","06_temporal_convergence.png")]:
        fig,ax=plt.subplots()
        sub=conv[conv.study==study]
        for method,g in sub.groupby("method"):
            ax.loglog(g[num],g.rmse,"o-",label=method.upper())
        ax.set(xlabel=xlabel,ylabel="RMSE (K)",title=title); ax.legend()
        _save(fig,figdir/name)

    stab=pd.read_csv(datadir/"stability.csv")
    fig,ax=plt.subplots()
    for method,g in stab.groupby("method"):
        ax.semilogy(g.requested_r,g.max_abs_any_time_K,"o-",label=method.upper())
    ax.axvline(0.5,color="k",ls="--",label="FTCS limit r = 0.5")
    ax.set(xlabel="Diffusion number, r",ylabel="Maximum |θ| over simulation (K)",title="Stability experiment")
    ax.legend(); _save(fig,figdir/"07_stability.png")

    val=pd.read_csv(datadir/"validation.csv")
    fig,ax=plt.subplots(); ax.bar(val.method,val.rmse)
    ax.set(ylabel="RMSE (K)",title="Method comparison: analytical validation")
    _save(fig,figdir/"08_method_comparison.png")

    eff=pd.read_csv(datadir/"efficiency.csv")
    fig,ax=plt.subplots()
    for method,g in eff.groupby("method"):
        ax.loglog(g.nx,g.runtime_s,"o-",label=method.upper())
    ax.set(xlabel="Number of spatial nodes, Nx",ylabel="Wall-clock time (s)",title="Computational time versus resolution")
    ax.legend(); _save(fig,figdir/"09_runtime_resolution.png")

    fig,ax=plt.subplots()
    for method,g in eff.groupby("method"):
        ax.loglog(g.runtime_s,g.rmse,"o-",label=method.upper())
    ax.set(xlabel="Wall-clock time (s)",ylabel="RMSE (K)",title="Accuracy versus computational cost")
    ax.legend(); _save(fig,figdir/"10_accuracy_cost.png")

    orders = pd.read_csv(datadir/"convergence_orders.csv")
    fig, ax = plt.subplots()
    labels = [f"{row.study.title()} — {row.method.upper()}" for row in orders.itertuples()]
    values = [row.observed_order for row in orders.itertuples()]
    ax.bar(labels, values)
    ax.axhline(2.0, color="k", ls="--", label="Second order")
    ax.axhline(1.0, color="0.4", ls=":", label="First order")
    ax.set(ylabel="Observed convergence order", title="Observed spatial and temporal orders")
    ax.tick_params(axis="x", rotation=35)
    ax.legend()
    _save(fig, figdir/"12_observed_convergence_orders.png")

    modes=pd.read_csv(datadir/"stability_modes.csv")
    fig,ax=plt.subplots()
    for method,g in modes.groupby("method"):
        ax.plot(g.r,g.amplification_magnitude,"o-",label=method.upper())
    ax.axhline(1.0,color="k",ls="--",label="Stability boundary |G| = 1")
    ax.set(xlabel="Diffusion number, r",ylabel="High-frequency amplification |G|",
           title="One-step amplification of the highest grid mode")
    ax.legend(); _save(fig,figdir/"11_high_frequency_amplification.png")

    fig, ax = plt.subplots()
    for method, group in modes.groupby("method"):
        ax.plot(group.r, group.theoretical_amplification, "o-", label=f"{method.upper()} theory")
        ax.scatter(group.r, group.measured_amplification, marker="x", label=f"{method.upper()} measured")
    ax.axhline(1.0, color="k", ls="--", linewidth=0.8)
    ax.axhline(-1.0, color="k", ls="--", linewidth=0.8)
    ax.set(xlabel="Diffusion number, r", ylabel="Signed amplification factor, G",
           title="Signed amplification of the highest grid mode")
    ax.legend(ncol=2)
    _save(fig, figdir/"13_signed_high_frequency_amplification.png")
