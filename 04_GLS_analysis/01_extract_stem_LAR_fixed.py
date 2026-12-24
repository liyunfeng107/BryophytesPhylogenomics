#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Stem-age KDE-LAR for five dated genus-level trees.
For each tip, its genus stem age = age of that tip's parent node.
Curve is sum_i NormalPDF(t | stem_i, sigma), NOT scipy.stats.gaussian_kde.
Time bins contain the exact mean density integral via Normal CDF differences.
"""
import argparse
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import Phylo
from scipy.special import ndtr

GROUPS = ('moss', 'liver', 'angio', 'fern', 'gymno')


def arguments():
    p = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    for g in GROUPS:
        p.add_argument(f'--{g}', required=True, help=f'Dated, rooted genus-level tree for {g}; one tip per genus; Newick/NEXUS')
    p.add_argument('--env', default=None, help='Optional original environment table (CSV) with time_ma and temperature/kpg')
    p.add_argument('--outdir', default='genus_LAR_results')
    p.add_argument('--sigmas', default='1', help='Comma-separated KDE bandwidths in Ma; Julia original used 1')
    p.add_argument('--step', type=float, default=0.1, help='Plot/sample resolution in Ma; Julia original used 0.1')
    p.add_argument('--max-ma', type=float, default=155, help='Analysis horizon, [0, max_ma] Ma')
    p.add_argument('--bins', default='1,2,3,4,5', help='Non-overlapping interval widths in Ma')
    p.add_argument('--ultrametric-tol-ma', type=float, default=0.01, help='Maximum permitted root-to-tip age deviation (Ma)')
    p.add_argument('--allow-root-polytomy', action='store_true', help='Allow tree root with >2 children (not usually recommended)')
    return p.parse_args()


def read_tree(path, tol, allow_root_polytomy=False):
    f = Path(path)
    if not f.is_file():
        raise ValueError(f'Tree file does not exist: {f}')
    fmt = 'nexus' if f.suffix.lower() in ('.nex', '.nexus') else 'newick'
    tr = Phylo.read(str(f), fmt)
    tips = tr.get_terminals()
    if len(tips) < 3:
        raise ValueError(f'{f}: Need at least 3 genera (tips)')
    names = [t.name for t in tips]
    if any(x is None or str(x).strip() == '' for x in names):
        raise ValueError(f'{f}: An unnamed tip is present')
    if len(set(names)) != len(names):
        raise ValueError(f'{f}: Duplicate tip labels present')
    if len(tr.root.clades) != 2 and not allow_root_polytomy:
        raise ValueError(f'{f}: Root degree={len(tr.root.clades)} (expected 2). Check rooting/outgroups; or explicitly pass --allow-root-polytomy')
    depths = {}
    parents = {}
    nodes = {}
    node_counter = [0]

    def traverse(node, depth):
        if node in depths:
            raise ValueError(f'{f}: Invalid repeated node')
        node_counter[0] += 1
        nodes[node] = node_counter[0]
        depths[node] = depth
        for c in node.clades:
            length = c.branch_length
            if length is None or not np.isfinite(length):
                raise ValueError(f'{f}: Missing or nonfinite branch length; tree must already be dated in Ma')
            if length < 0:
                raise ValueError(f'{f}: Negative branch length {length}; cannot use as dated tree')
            parents[c] = node
            traverse(c, depth + float(length))

    traverse(tr.root, 0.0)
    leaf_depths = np.array([depths[t] for t in tips], dtype=float)
    height = float(np.median(leaf_depths))
    range_depth = float(leaf_depths.max() - leaf_depths.min())
    if range_depth > tol:
        raise ValueError(f'{f}: Non-ultrametric root-to-tip spread {range_depth:.6f} Ma > {tol} Ma; are branch lengths really in Ma?')
    # In an ultrametric extant-only tree, time since present of parent = root height - root->parent distance.
    out = []
    for tip in tips:
        parent = parents.get(tip)
        if parent is None:
            raise ValueError(f'{f}: Tip has no parent')
        age = height - depths[parent]
        if age < -tol:
            raise ValueError(f'{f}: Negative stem age: {tip.name}: {age}')
        out.append((str(tip.name), max(age, 0.), f'N{nodes[parent]:06d}', len(parent.clades)))
    df = pd.DataFrame(out, columns=['genus', 'stem_age_ma', 'parent_node', 'parent_outdegree'])
    meta = dict(tree=str(f), n_genera=len(tips), root_age_ma=height,
                root_to_tip_spread_ma=range_depth, n_polytomies=sum(len(c.clades)>2 for c in tr.get_nonterminals()),
                n_distinct_parent_nodes=df.parent_node.nunique(),
                age_min_ma=float(df.stem_age_ma.min()), age_max_ma=float(df.stem_age_ma.max()),
                n_above_max_ma=None)
    return df, meta


def kde_values(grid, ages, sigma, chunk=256):
    y = np.zeros(len(grid), dtype=np.float64)
    for i in range(0, len(ages), chunk):
        aa = np.asarray(ages[i:i+chunk])
        z = (grid[:, None] - aa[None, :]) / sigma
        y += (np.exp(-0.5 * z * z) / np.sqrt(2.0 * np.pi)).sum(axis=1) / sigma
    return y


def kde_bin_average(left, right, ages, sigma, chunk=256):
    # Exact integral of Gaussian PDFs within each bin / duration.
    total = np.zeros(len(left), dtype=np.float64)
    for i in range(0, len(ages), chunk):
        aa = np.asarray(ages[i:i+chunk], dtype=np.float64)
        z_hi = (right[:, None] - aa[None, :]) / sigma
        z_lo = (left[:, None] - aa[None, :]) / sigma
        total += np.sum(ndtr(z_hi) - ndtr(z_lo), axis=1)
    return total / (right - left)


def make_edges(width, max_ma):
    # Nonoverlapping full bins only; exclude partial oldmost bin.
    n = int(np.floor((max_ma + 1e-10) / width))
    if n < 1:
        raise ValueError(f'Bin width {width} larger than --max-ma {max_ma}')
    left = np.arange(n, dtype=np.float64) * width
    right = left + width
    return left, right


def format_width(x):
    return (('%g' % x).replace('.', 'p'))


def env_for_bins(env, left, right):
    if env is None:
        return pd.DataFrame(index=np.arange(len(left)))
    # Each original integer time_ma labels [t,t+1) in binned summary.
    # General timestamp inclusion [left,right), with means for continuous variables,
    # max for pulse indicator. No interpolation is used in primary binned analysis.
    extra = {}
    cols = [c for c in env.columns if c != 'time_ma']
    for col in cols:
        vals = []
        x = pd.to_numeric(env['time_ma'], errors='coerce').to_numpy(dtype=float)
        y = pd.to_numeric(env[col], errors='coerce').to_numpy(dtype=float)
        for l, r in zip(left, right):
            mask = (x >= l - 1e-10) & (x < r - 1e-10) & np.isfinite(y)
            if not np.any(mask):
                vals.append(np.nan)
            elif col.lower() in ('kpg', 'k-pg', 'k_pg'):
                # The original kpg variable denotes a post-K-Pg PERIOD (0/1),
                # not a one-off pulse. In a bin crossing the boundary, use
                # the fraction of constituent 1-Ma intervals in that regime.
                vals.append(float(np.mean(y[mask])))
            elif col.lower().startswith('pulse'):
                # Preserve original max aggregation for genuine pulse indicators.
                vals.append(float(np.max(y[mask])))
            else:
                vals.append(float(np.mean(y[mask])))
        dest = col if col in ('temperature','kpg') else f'original_{col}'
        extra[dest] = vals
    return pd.DataFrame(extra)


def env_for_curve(env, grid):
    if env is None:
        return {}
    # Interpolation strictly for plotting (not independent measurements).
    out = {}
    for col in env.columns:
        if col == 'time_ma':
            continue
        x = pd.to_numeric(env.time_ma, errors='coerce').to_numpy(dtype=float)
        y = pd.to_numeric(env[col], errors='coerce').to_numpy(dtype=float)
        ok = np.isfinite(x) & np.isfinite(y)
        if ok.sum() < 2:
            continue
        x, y = x[ok], y[ok]
        o = np.argsort(x)
        x, y = x[o], y[o]
        if col.lower() in ('kpg', 'k-pg','k_pg') or col.lower().startswith('pulse'):
            # Preserve the original discrete pulse within each 1-Ma source interval.
            idx = np.searchsorted(x, grid, side='right') - 1
            z = np.full(len(grid), np.nan)
            good = (idx >= 0) & (grid < x[-1] + 1)
            z[good] = y[np.clip(idx[good], 0, len(y)-1)]
        else:
            z = np.interp(grid, x, y, left=np.nan, right=np.nan)
        dest = col if col in ('temperature','kpg') else f'original_{col}'
        out[dest] = z
    return out


def main():
    a = arguments()
    if a.step <= 0 or a.max_ma <= 0:
        raise ValueError('step and max-ma must be positive')
    sigmas = [float(x) for x in a.sigmas.split(',')]
    widths = [float(x) for x in a.bins.split(',')]
    if any(s <= 0 for s in sigmas) or any(w <= 0 for w in widths):
        raise ValueError('All sigmas and bins must be > 0')
    if len(sigmas) != len(set(sigmas)) or len(widths) != len(set(widths)):
        raise ValueError('Duplicate sigmas/bin widths')
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    ages_by_group = {}
    metas = {}
    combined_stems = []
    for g in GROUPS:
        df, meta = read_tree(getattr(a, g), a.ultrametric_tol_ma, a.allow_root_polytomy)
        df.insert(0, 'group', g)
        df.to_csv(out / f'stem_ages_{g}.csv', index=False)
        ages_by_group[g] = df.stem_age_ma.to_numpy(dtype=float)
        meta['n_above_max_ma'] = int(np.sum(ages_by_group[g] > a.max_ma))
        metas[g] = meta
        combined_stems.append(df)
        print(f'[{g}] N={meta["n_genera"]}, root age={meta["root_age_ma"]:.3f} Ma, stem range={meta["age_min_ma"]:.3f}..{meta["age_max_ma"]:.3f} Ma, polytomies={meta["n_polytomies"]}')
    pd.concat(combined_stems, ignore_index=True).to_csv(out / 'stem_ages_all.csv', index=False)

    env = None
    if a.env:
        env = pd.read_csv(a.env)
        if 'time_ma' not in env.columns:
            raise ValueError('Environment CSV lacks time_ma')
        env['time_ma'] = pd.to_numeric(env.time_ma, errors='coerce')
        if env.time_ma.isna().any() or env.time_ma.duplicated().any():
            raise ValueError('Environment time_ma has NA or duplicate values')
        print('[environment] columns:', ', '.join(env.columns))
    else:
        print('[environment] Not supplied: GLS tables include only LAR predictors and time. No temperature/kpg values fabricated.')

    n = int(round(a.max_ma / a.step))
    grid = np.arange(n+1, dtype=float) * a.step
    grid = grid[grid <= a.max_ma + 1e-8]
    if not np.isclose(grid[-1], a.max_ma, atol=1e-7):
        print('[WARN] --max-ma is not a multiple of --step: curve stops before max_ma', file=sys.stderr)

    summary = []
    for sigma in sigmas:
        d = out / f'sigma_{format_width(sigma)}Ma'
        d.mkdir(parents=True, exist_ok=True)
        curve = pd.DataFrame({'time_ma': grid})
        for g in GROUPS:
            curve[f'{g}_LAR'] = kde_values(grid, ages_by_group[g], sigma)
        curve['fern_gymno_LAR'] = curve['fern_LAR'] + curve['gymno_LAR']
        for col, val in env_for_curve(env, grid).items():
            curve[col] = val
        curve.to_csv(d / f'LAR_curve_{format_width(a.step)}Ma.csv', index=False)
        print(f'[sigma={sigma:g}] pointwise KDE curve: {len(curve)} rows')

        for width in [a.step] + [w for w in widths if not np.isclose(w, a.step)]:
            left, right = make_edges(width, a.max_ma)
            dat = pd.DataFrame({'time_ma': (left+right)/2, 'bin_start_ma':left,
                                'bin_end_ma':right, 'bin_width_ma':width})
            for g in GROUPS:
                vals = kde_bin_average(left, right, ages_by_group[g], sigma)
                dat[f'{g}_LAR'] = vals
                # Number of observed stem ages in each interval (not KDE smoothed).
                valid_ages = ages_by_group[g][(ages_by_group[g] >= left[0]) & (ages_by_group[g] < right[-1])]
                counts, _ = np.histogram(valid_ages, bins=np.append(left, right[-1]))
                dat[f'{g}_stem_event_count'] = counts
            dat['fern_gymno_LAR'] = dat['fern_LAR'] + dat['gymno_LAR']
            env_bins = env_for_bins(env, left, right)
            for col in env_bins.columns:
                # Preserve the observed environmental values; no artificial interpolation in bins.
                dat[col] = env_bins[col].to_numpy()
            f = d / f'LAR_GLS_{format_width(width)}Ma.csv'
            dat.to_csv(f, index=False)
            summary.append(dict(sigma_ma=sigma, bin_width_ma=width, n_rows=len(dat),
                                first_ma=float(left[0]), last_ma=float(right[-1]), file=str(f)))
        # Include a diagnostic line plot, not needed for model fitting.
        try:
            import matplotlib
            matplotlib.use('Agg')
            import matplotlib.pyplot as plt
            fig, ax = plt.subplots(figsize=(10,5))
            for g in GROUPS:
                ax.plot(curve.time_ma, curve[f'{g}_LAR'], label=g)
            ax.set_xlim(a.max_ma, 0)
            ax.set_xlabel('Time (Ma)')
            ax.set_ylabel('Summed genus stem-age Gaussian density (genera / Ma)')
            ax.legend(ncol=5, frameon=False)
            fig.tight_layout()
            fig.savefig(d/'LAR_5groups.pdf')
            plt.close(fig)
        except ImportError:
            print('[WARN] matplotlib unavailable; skipped PDF plot')

    pd.DataFrame(summary).to_csv(out/'file_manifest.csv', index=False)
    with open(out/'tree_qc.json', 'w', encoding='utf-8') as f:
        json.dump(dict(inputs=metas, parameters=dict(sigmas=sigmas, step_ma=a.step,
            max_ma=a.max_ma, bins_ma=widths, environment_file=a.env,
            genus_stem_definition='age of tip parent node',
            note='KDE sum is NOT divided by genus count; pointwise resolution is not independent sample size')), f, ensure_ascii=False, indent=2)
    print('[DONE] Outputs:', out.resolve())
    print('[IMPORTANT] 0.1-Ma KDE intervals are highly dependent and are NOT 0.1-Ma independent observations.')
    print('[IMPORTANT] If a tree includes outgroups, prune them BEFORE running and confirm root ages remain appropriate.')

if __name__ == '__main__':
    try:
        main()
    except Exception as e:
        print(f'[ERROR] {type(e).__name__}: {e}', file=sys.stderr)
        sys.exit(2)
