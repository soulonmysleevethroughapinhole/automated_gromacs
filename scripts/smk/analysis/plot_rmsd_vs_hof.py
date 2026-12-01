#!/usr/bin/env python3
import os
import sys
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from scipy import stats

def load_and_merge_data(rmsd_csv: str, hof_csv: str) -> pd.DataFrame:
	"""Loads RMSD and Heat of Formation CSVs and merges them reliably."""
	if not os.path.exists(rmsd_csv):
		raise FileNotFoundError(f"RMSD CSV not found: {rmsd_csv}")
	if not os.path.exists(hof_csv):
		raise FileNotFoundError(f"HOF CSV not found: {hof_csv}")

	df_rmsd = pd.read_csv(rmsd_csv)
	df_hof = pd.read_csv(hof_csv)

	# 1. Standardize RMSD Column Name (case-insensitive search)
	rmsd_col = None
	for col in ['pymol_em_rmsd_ca_a', 'rmsd_ca_a', 'rmsd_ca_A', 'RMSD', 'rmsd']:
		if col in df_rmsd.columns:
			rmsd_col = col
			break
	if not rmsd_col:
		raise KeyError(f"Could not find an RMSD column in {rmsd_csv}. Found: {list(df_rmsd.columns)}")

	df_rmsd = df_rmsd.rename(columns={rmsd_col: 'RMSD'})

	# 2. Standardize HoF Column Name & Calculate Relative dHOF
	if 'mopac_traj_relative_dh_f' in df_hof.columns:
		df_hof['dHOF'] = df_hof['mopac_traj_relative_dh_f']
	elif 'hof' in df_hof.columns:
		df_hof['dHOF'] = df_hof['hof'] - df_hof['hof'].iloc[0]
	else:
		raise KeyError(f"Could not find a Heat of Formation column in {hof_csv}")

	# 3. Robust Merge on time_ns or frame
	if 'time_ns' in df_rmsd.columns and 'time_ns' in df_hof.columns:
		df_rmsd['time_ns'] = df_rmsd['time_ns'].astype(float).round(2)
		df_hof['time_ns'] = df_hof['time_ns'].astype(float).round(2)
		merged_df = pd.merge_asof(
			df_rmsd.sort_values('time_ns'),
			df_hof.sort_values('time_ns'),
			on='time_ns',
			direction='nearest',
			tolerance=0.1
		)
	elif 'frame' in df_rmsd.columns and 'frame' in df_hof.columns:
		merged_df = pd.merge(df_hof, df_rmsd, on='frame', how='inner')
	else:
		n = min(len(df_rmsd), len(df_hof))
		merged_df = pd.concat([df_rmsd.iloc[:n].reset_index(drop=True), df_hof.iloc[:n].reset_index(drop=True)], axis=1)

	return merged_df.sort_values('time_ns').dropna()


def plot_correlation(df: pd.DataFrame, pdb: str, source: str, model_id: str, out_png: str):
	"""Generates scatterplot of RMSD vs Heat of Formation with linear regression & R-squared."""
	x = df['RMSD']
	y = df['dHOF']

	# Safely compute linear regression (handles zero variance)
	slope, intercept, r_value, p_value, std_err = np.nan, np.nan, np.nan, np.nan, np.nan
	r_squared = np.nan

	if len(x) > 1 and x.nunique() > 1 and y.nunique() > 1:
		try:
			slope, intercept, r_value, p_value, std_err = stats.linregress(x, y)
			r_squared = r_value**2
		except ValueError:
			pass

	plt.figure(figsize=(8, 6))
	sns.scatterplot(x=x, y=y, alpha=0.7, color='#1f77b4', s=40)

	# Add trendline and R-squared annotation if regression succeeds
	if not np.isnan(slope):
		x_vals = np.array([x.min(), x.max()])
		plt.plot(x_vals, intercept + slope * x_vals, color='#d62728', linewidth=2, label='Linear Fit')
		plt.text(
			0.05, 0.93, f'$R^2 = {r_squared:.3f}$',
			transform=plt.gca().transAxes,
			fontsize=13, verticalalignment='top',
			bbox=dict(boxstyle='round,pad=0.5', facecolor='white', edgecolor='gray', alpha=0.85)
		)

	plt.xlabel(r'C$\alpha$ Root Mean Square Deviation ($\mathrm{\AA}$)', fontsize=12)
	plt.ylabel(r'Relatív $\Delta H_f$ ($\mathrm{kJ/mol}$)', fontsize=12)
	plt.title(f'RMSD vs. Heat of Formation: {pdb} ({source}/{model_id})', fontsize=13, fontweight='bold')
	plt.grid(True, linestyle='--', alpha=0.3)

	os.makedirs(os.path.dirname(os.path.abspath(out_png)), exist_ok=True)
	plt.tight_layout()
	plt.savefig(out_png, dpi=300)
	plt.close()
	
	r2_str = f"{r_squared:.4f}" if not np.isnan(r_squared) else "N/A"
	print(f"✅ Saved correlation plot ($R^2 = {r2_str}$): {out_png}")


def main():
	if len(sys.argv) < 4:
		print("Usage: python plot_rmsd_vs_hof.py <rmsd_csv> <hof_csv> <output_png> [pdb] [source] [model_id]")
		sys.exit(1)

	rmsd_csv = sys.argv[1]
	hof_csv = sys.argv[2]
	out_png = sys.argv[3]

	pdb = sys.argv[4] if len(sys.argv) > 4 else "PDB"
	source = sys.argv[5] if len(sys.argv) > 5 else "Source"
	model_id = sys.argv[6] if len(sys.argv) > 6 else "Model"

	df = load_and_merge_data(rmsd_csv, hof_csv)
	plot_correlation(df, pdb, source, model_id, out_png)


if __name__ == "__main__":
	main()