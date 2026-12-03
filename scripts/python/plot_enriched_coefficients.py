#!/usr/bin/env python3
"""Project POD coordinates and plot enriched ROM family coefficients.

Input NPZ contains times, E (columns [V,A]), forward/adjoint ROM coefficient
matrices (time x rank), current POD bases Uf/Ua, their temporal coefficients
(time x rank), lifts and means (spatial vectors), and diagonal positive mass.
This utility keeps projection algebra independent from the simulation driver.
"""
from __future__ import annotations
import argparse
from pathlib import Path
import warnings
import numpy as np


def project_own(U, a, family, lift, mean, mass):
    # Expansion coordinates live in ``family``; therefore solve with its
    # Gram matrix.  The current trajectory POD basis U only enters the cross
    # overlap L = family^T M U.
    a = np.asarray(a)
    single = a.ndim == 1
    if single:
        a = a[None, :]
    G = family.T @ (mass[:, None] * family)
    L = family.T @ (mass[:, None] * U)
    rhs = a @ L.T + (family.T @ (mass * (mean - lift)))[:, None].T
    projected = np.linalg.solve(G, rhs.T).T
    return projected[0] if single else projected


def project_enriched(E, q, lift, mass):
    H = E.T @ (mass[:, None] * E)
    rhs = (q - lift) @ (mass[:, None] * E)
    return np.linalg.solve(H, rhs.T).T


def outside_fraction(z, GV, GA, C):
    nf, na = GV.shape[0], GA.shape[0]
    H = np.block([[GV, C], [C.T, GA]])
    Sf = GA - C.T @ np.linalg.solve(GV, C)
    Sa = GV - C @ np.linalg.solve(GA, C.T)
    z = np.asarray(z)
    single = z.ndim == 1
    if single:
        z = z[None, :]
    out = []
    for row in z:
        alpha, beta = row[:nf], row[nf:nf+na]
        num = beta @ Sf @ beta
        den = row @ H @ row
        out.append(np.sqrt(max(0., num) / den) if den > 0 else 0.)
    result = np.asarray(out)
    return result[0] if single else result

def outside_fraction_adjoint(z, GV, GA, C):
    nf, na = GV.shape[0], GA.shape[0]
    H = np.block([[GV, C], [C.T, GA]])
    Sa = GV - C @ np.linalg.solve(GA, C.T)
    z=np.asarray(z); single=z.ndim == 1
    if single: z=z[None,:]
    out=[]
    for row in z:
        alpha=row[:nf]; den=row @ H @ row; num=alpha @ Sa @ alpha
        out.append(np.sqrt(max(0., num)/den) if den>0 else 0.)
    result=np.asarray(out)
    return result[0] if single else result


def trapezoid(y, x):
    """Integrate with NumPy 1.x and 2.x naming compatibility."""
    integrate = getattr(np, "trapezoid", None)
    if integrate is None:
        integrate = np.trapz
    return integrate(y, x)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("archive", nargs="?", default="enriched_coefficients.npz")
    ap.add_argument("--output", default="enriched_coefficients.png")
    ap.add_argument("--outer-dir", help="Neko rom_output/outer_NNN directory")
    ap.add_argument("--pod-reference", choices=("own", "enriched"), default="own",
                    help="POD reference coordinates to overlay (default: own-family projection)")
    args = ap.parse_args(argv)
    if args.outer_dir:
        import csv
        root=Path(args.outer_dir)
        # Accept either rom_output or a single outer_NNN directory.
        if not (root/"reduced_system").is_dir() and (root/"rom_output").is_dir(): root=root/"rom_output"
        outers=sorted(root.glob("outer_[0-9][0-9][0-9]")) if not (root/"reduced_system").is_dir() else [root]
        if not outers: raise FileNotFoundError(f"no outer_NNN directories below {root}")
        def table(p):
            with p.open(newline="") as h: rows=list(csv.DictReader(h))
            # A live export can be observed while its final CSV row is still
            # being flushed. Ignore only structurally incomplete rows.
            rows=[r for r in rows if None not in r.values() and all(v is not None for v in r.values())]
            return rows
        def values(rows, key): return np.asarray([float(r[key].strip()) for r in rows])
        import matplotlib.pyplot as plt
        fig,axes=plt.subplots(2,2,sharex=True,figsize=(13,9))
        metric_fig,metric_axes=plt.subplots(1,2,sharex=True,figsize=(12,4))
        metric_count=0
        integrated_eta={"forward":{}, "adjoint":{}}
        trajectory_count = 0
        missing_pod_reference = False
        inner_styles=("-", "--", "-.", ":", (0, (5, 1, 1, 1)), (0, (1, 1)))
        for outer in outers:
            if not (outer/"reduced_system"/"family_indices.csv").exists(): continue
            fi=table(outer/"reduced_system"/"family_indices.csv")
            fidx=[int(r["dictionary_index"])-1 for r in fi if r["family"]=="forward"]
            aidx=[int(r["dictionary_index"])-1 for r in fi if r["family"]=="adjoint"]
            overlap_path=outer/"family_overlaps.csv"
            if not overlap_path.exists():
                overlap_path=outer/"reduced_system"/"family_overlaps.csv"
            if overlap_path.exists():
                ov=table(overlap_path); nf,na=len(fidx),len(aidx)
                GV=np.zeros((nf,nf)); GA=np.zeros((na,na)); C=np.zeros((nf,na))
                for r in ov:
                    i,j=int(r["row_mode"])-1,int(r["column_mode"])-1
                    v=float(r["weighted_overlap"])
                    rf,cf=r["row_family"],r["column_family"]
                    if rf=="forward" and cf=="forward": GV[i,j]=v
                    elif rf=="adjoint" and cf=="adjoint": GA[i,j]=v
                    elif rf=="forward" and cf=="adjoint": C[i,j]=v
                    elif rf=="adjoint" and cf=="forward": C[j,i]=v
            else:
                # The Neko exporter already writes the full active mass Gram.
                # Use it when the Python postprocessor did not emit the
                # expanded overlap CSV (for example, in older long runs).
                mass_path=outer/"reduced_system"/"trial_mass.csv"
                if not mass_path.exists(): mass_path=outer/"reduced_system"/"H.csv"
                if mass_path.exists():
                    mass=np.loadtxt(mass_path,delimiter=",")
                    idx=np.asarray(fidx+aidx,dtype=int)
                    if mass.ndim==2 and idx.size and int(idx.max())<mass.shape[0]:
                        GV=mass[np.ix_(fidx,fidx)]
                        GA=mass[np.ix_(aidx,aidx)]
                        C=mass[np.ix_(fidx,aidx)]
                        overlap_path=mass_path
            refs={}
            for fam in ("forward", "adjoint"):
                suffix = "pod_projection" if args.pod_reference == "own" else "enriched_pod_projection"
                p = outer / f"{fam}_{suffix}.csv"
                if p.exists(): refs[fam] = table(p)
            for solution, own, opposite in (("forward",fidx,aidx),("adjoint",aidx,fidx)):
                # Driver projection exports contain coordinates in both families.
                projection_files=sorted(outer.glob(f"{solution}_projection_inner_*.csv"))
                raw_coefficients=False
                if not projection_files:
                    # The reduced ODE CSV stores the active enriched
                    # coordinates directly. This supports plotting ROM
                    # trajectories when an older run lacks projection CSVs.
                    projection_files=sorted(outer.glob(f"{solution}_coefficients_inner_*.csv"))
                    raw_coefficients=True
                for p in projection_files:
                    rows=table(p)
                    if not rows: continue
                    if raw_coefficients:
                        raw_prefix="a_" if solution=="forward" else "lambda_"
                        raw_cols=sorted(
                            (c for c in rows[0] if c.startswith(raw_prefix)),
                            key=lambda c:int(c[len(raw_prefix):]),
                        )
                        dictionary_indices=sorted(fidx+aidx)
                        if (len(raw_cols)!=len(dictionary_indices)
                                or dictionary_indices!=list(range(len(raw_cols)))):
                            continue
                        rows=[dict(row, **{
                            f"enriched_{i+1}":row[col]
                            for i,col in enumerate(raw_cols)
                        }) for row in rows]
                    t=values(rows,"time"); cols=list(rows[0]); inner=p.stem.rsplit("_",1)[-1]
                    trajectory_count += 1
                    if overlap_path.exists():
                        # The physical expansion vector is the full enriched
                        # solve, not the separate mass-weighted family
                        # projections (which contain cross-family mixing).
                        ecols=[f"enriched_{i+1}" for i in range(len(fidx)+len(aidx))]
                        if all(c in cols for c in ecols):
                            z=np.column_stack([values(rows,c) for c in ecols])
                            if solution=="forward":
                                eta=outside_fraction(z,GV,GA,C); metric_axes[0].plot(t,eta,lw=.9,alpha=.55,label=f"{outer.name} inner {inner}")
                                H=np.block([[GV,C],[C.T,GA]]); S=GA-C.T@np.linalg.solve(GV,C)
                                num=np.einsum("ij,jk,ik->i",z[:,len(fidx):],S,z[:,len(fidx):]); den=np.einsum("ij,jk,ik->i",z,H,z)
                                integrated_eta["forward"].setdefault(outer.name,[]).append((int(inner),np.sqrt(trapezoid(np.maximum(0.,num),t)/max(trapezoid(np.maximum(0.,den),t),1.e-300))))
                            else:
                                eta=outside_fraction_adjoint(z,GV,GA,C); metric_axes[1].plot(t,eta,lw=.9,alpha=.55,label=f"{outer.name} inner {inner}")
                                H=np.block([[GV,C],[C.T,GA]]); S=GV-C@np.linalg.solve(GA,C.T)
                                num=np.einsum("ij,jk,ik->i",z[:,:len(fidx)],S,z[:,:len(fidx)]); den=np.einsum("ij,jk,ik->i",z,H,z)
                                integrated_eta["adjoint"].setdefault(outer.name,[]).append((int(inner),np.sqrt(trapezoid(np.maximum(0.,num),t)/max(trapezoid(np.maximum(0.,den),t),1.e-300))))
                            metric_count+=1
                    style = inner_styles[int(inner) % len(inner_styles)]
                    opacity = 0.9 if inner == "000" else max(0.35, 0.8 - 0.12 * int(inner))
                    # Expansion coordinates come from the full enriched solve;
                    # separate family projections are not expansion factors.
                    ecol=[k for k in cols if k.startswith("enriched_")]
                    split=len(fidx)
                    solution_column=0 if solution=="forward" else 1
                    family_specs=((0,fidx),(1,aidx))
                    for family_row, dictionary_modes in family_specs:
                        ax=axes[family_row,solution_column]
                        modecols=[ecol[i] for i in dictionary_modes]
                        for k,c in enumerate(modecols):
                            ax.plot(t,values(rows,c),linestyle=style,lw=.9,
                                    alpha=opacity,color=f"C{dictionary_modes[k]%10}",
                                    label=f"inner {inner}" if k==0 else None)
            # Plot POD reference projections in the selected coordinates.
            for fam in ("forward", "adjoint"):
                if fam in refs:
                    rows=refs[fam]; t=values(rows,"time")
                    solution_column=0 if fam=="forward" else 1
                    own_row=0 if fam=="forward" else 1
                    other_row=1-own_row
                    own_ax=axes[own_row,solution_column]
                    other_ax=axes[other_row,solution_column]
                    if args.pod_reference == "own":
                        prefix = f"{fam}_family_"
                        cols=[k for k in rows[0] if k.startswith(prefix)]
                        indices=fidx if fam=="forward" else aidx
                        for j,k in enumerate(cols):
                            own_ax.plot(t,values(rows,k),"--",lw=1.5,alpha=.9,
                                        color=f"C{indices[j]%10}",
                                        label=f"{fam} POD own-family" if j==0 else None)
                        other_ax.plot(t,np.zeros_like(t),"--",lw=1.,alpha=.8,
                                      color="black",
                                      label=f"{fam} POD opposite-family = 0")
                    else:
                        cols=[k for k in rows[0] if k.startswith("enriched_")]
                        for j,di in enumerate(fidx):
                            if di<len(cols):
                                axes[0,solution_column].plot(
                                    t,values(rows,cols[di]),"--",lw=1.5,alpha=.9,
                                    color=f"C{di%10}",
                                    label=f"{fam} enriched POD reference" if j==0 else None)
                        for j,di in enumerate(aidx):
                            if di<len(cols):
                                axes[1,solution_column].plot(
                                    t,values(rows,cols[di]),"--",lw=1.5,alpha=.9,
                                    color=f"C{di%10}",
                                    label=f"{fam} enriched POD reference" if j==0 and not fidx else None)
                else:
                    missing_pod_reference = True
        if trajectory_count == 0:
            raise RuntimeError(
                "no usable ROM coefficient histories were found; expected "
                "projection_inner_NNN.csv or full-rank *_coefficients_inner_NNN.csv "
                "under the selected outer directory"
            )
        titles=("Forward solution · forward modes ($\\alpha_f$)",
                "Adjoint solution · forward modes ($\\alpha_a$)",
                "Forward solution · adjoint modes ($\\beta_f$)",
                "Adjoint solution · adjoint modes ($\\beta_a$)")
        for ax,title in zip(axes.flat,titles): ax.set_title(title); ax.set_xlabel("time"); ax.grid(alpha=.2)
        for ax in axes.flat:
            if ax.lines:
                handles, labels = ax.get_legend_handles_labels()
                unique = dict(zip(labels, handles))
                ax.legend(unique.values(), unique.keys(), fontsize=7, loc="upper left")
        title="Mode colour is consistent across iterations; line style identifies the inner update"
        if missing_pod_reference:
            title += "\nPOD reference unavailable for this run; showing active ROM ODE trajectories"
            warnings.warn("POD projection CSVs are unavailable; the figure contains ROM ODE histories only")
        fig.suptitle(title, fontsize=10)
        fig.tight_layout(rect=(0,0,.81,1)); fig.savefig(args.output,dpi=160); fig.savefig(str(Path(args.output).with_suffix('.pdf')))
        if metric_count:
            metric_axes[0].set_title(r"Forward trajectory outside fraction $\eta_f$")
            metric_axes[1].set_title(r"Adjoint trajectory outside fraction $\eta_a$")
            for ax in metric_axes: ax.set_xlabel("time"); ax.set_ylabel("outside fraction"); ax.set_ylim(bottom=0); ax.grid(alpha=.2); ax.legend(fontsize=7)
            metric_fig.tight_layout()
            metric_path=Path(args.output).with_name(Path(args.output).stem+"_outside_metric"+Path(args.output).suffix)
            metric_fig.savefig(metric_path,dpi=160); metric_fig.savefig(metric_path.with_suffix(".pdf"))
            int_fig,int_axes=plt.subplots(1,2,figsize=(10,4),sharex=True)
            for idx,fam in enumerate(("forward","adjoint")):
                for outer_name,items in integrated_eta[fam].items():
                    items=sorted(items)
                    int_axes[idx].plot([x[0] for x in items],[x[1] for x in items],marker="o",label=outer_name)
                int_axes[idx].set_title(f"Integrated outside-family contribution: {fam}")
                int_axes[idx].set_xlabel("inner optimisation iteration")
                int_axes[idx].set_ylabel("integrated relative norm")
                int_axes[idx].set_ylim(bottom=0); int_axes[idx].grid(alpha=.2); int_axes[idx].legend(fontsize=7)
            int_fig.tight_layout()
            int_path=Path(args.output).with_name(Path(args.output).stem+"_integrated_outside_family.png")
            int_fig.savefig(int_path,dpi=160); int_fig.savefig(int_path.with_suffix(".pdf"))
        return
    with np.load(args.archive) as d:
        t, nf = d["times"], int(d["n_forward"])
        curves = [("POD own-family", np.c_[d["pod_forward"], np.zeros((len(t), int(d["n_adjoint"])))], np.c_[np.zeros((len(t),nf)), d["pod_adjoint"]], "--", .8)]
        for key in sorted(k for k in d.files if k.startswith("rom_forward_")):
            suffix=key[len("rom_forward_"):]
            curves.append(("ROM "+suffix, d[key], d["rom_adjoint_"+suffix], "-", .9))
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(2, 2, sharex=True, figsize=(12, 8))
    for name, f, a, style, alpha in curves:
        for j in range(nf): axes[0,0].plot(t, f[:,j], style, alpha=alpha, label=name if j == 0 else None)
        for j in range(nf): axes[0,1].plot(t, a[:,j], style, alpha=alpha, label=name if j == 0 else None)
        for j in range(nf, f.shape[1]): axes[1,0].plot(t, f[:,j], style, alpha=alpha, label=name if j == nf else None)
        for j in range(nf, a.shape[1]): axes[1,1].plot(t, a[:,j], style, alpha=alpha, label=name if j == nf else None)
    axes[0,1].set_title("Forward solution: adjoint family")
    axes[1,0].set_title("Adjoint solution: forward family")
    axes[0,0].set_title("Forward solution: forward family")
    axes[1,1].set_title("Adjoint solution: adjoint family")
    for ax in axes.flat: ax.set_xlabel("time"); ax.legend()
    fig.tight_layout(); fig.savefig(args.output, dpi=160)
    fig.savefig(str(Path(args.output).with_suffix(".pdf")))

if __name__ == "__main__": main()
