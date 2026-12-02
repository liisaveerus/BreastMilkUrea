import os
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

# Global Typography & Style Configuration
plt.rcParams['font.sans-serif'] = 'Arial'
plt.rcParams['font.family'] = 'sans-serif'

STRAIN_NAMES = [
    'Bifidobacterium breve HMXZ005',
    'Bifidobacterium longum ECAM C038.08 D187',
]

UREA_CONCS = [0, 0.3, 0.6, 0.9, 1.2, 1.5, 1.8, 3.0, 5.0, 10.0]
UREA_LABELS = [str(c) for c in UREA_CONCS]
X_INDICES = np.arange(len(UREA_CONCS))

# Custom Color Function
def get_urea_color(conc):
    if conc == 0:
        return 'black'          # Control: 0 mM urea
    elif 0.3 <= conc <= 0.9:
        return 'magenta'        # Physiological
    elif 1.2 <= conc <= 3.0:
        return 'silver'         # Formula values
    else:
        return 'green'          # Supraphysiological

CONC_COLORS = [get_urea_color(c) for c in UREA_CONCS]

# Plate Mapping
REPL_ROWS = ['B', 'C', 'D', 'E', 'F', 'G']  # 6 Replicates
CONC_COLS = list(range(2, 12))             # Cols 2–11 map to UREA_CONCS

ALL_ROWS = ['A', 'B', 'C', 'D', 'E', 'F', 'G', 'H']
ALL_COLS = list(range(1, 13))

BLANK_WELLS = [f"{r}{c}" for r in ALL_ROWS for c in ALL_COLS if r in ['A', 'H'] or c in [1, 12]]

# ==============================================================================
# HELPER: TIME CONVERSION (HH:MM:SS -> Decimal Hours)
# ==============================================================================
def parse_time_to_hours(val):
    if pd.isna(val):
        return 0.0
    
    if hasattr(val, 'hour'):
        return val.hour + (val.minute / 60.0) + (val.second / 3600.0)
        
    val_str = str(val).strip()
    parts = val_str.split(':')
    
    if len(parts) == 3:
        try:
            hours, minutes, seconds = float(parts[0]), float(parts[1]), float(parts[2])
            return hours + (minutes / 60.0) + (seconds / 3600.0)
        except ValueError:
            pass
            
    try:
        return float(val)
    except ValueError:
        return 0.0

# ==============================================================================
# STEP 1: BLANK TIME-SERIES DATA & EXCEL EXPORT
# ==============================================================================
def process_and_blank_timeseries(filepath):
    xls = pd.ExcelFile(filepath)
    blanked_sheets = {}

    for sheet_name in xls.sheet_names:
        df = pd.read_excel(xls, sheet_name=sheet_name)
        
        well_cols = [c for c in df.columns if str(c).lower() != 'time']
        valid_blank_wells = [w for w in BLANK_WELLS if w in well_cols]

        blank_means = df[valid_blank_wells].mean(axis=1)

        df_blanked = df.copy()
        for w_col in well_cols:
            df_blanked[w_col] = df_blanked[w_col] - blank_means

        blanked_sheets[str(sheet_name)] = df_blanked

    with pd.ExcelWriter('BifidoData.xlsx') as writer:
        for sheet_name, df_b in blanked_sheets.items():
            df_b.to_excel(writer, sheet_name=str(sheet_name), index=False)

    return blanked_sheets

# ==============================================================================
# MAIN PIPELINE
# ==============================================================================
def main():
    blanked_ts = process_and_blank_timeseries("../RawData/RawBifidoData.xlsx")

    # Step 3: Delta OD inside RawData (4-6h avg minus 0-10m avg)
    plot3_data = {}
    for sheet_key, df in blanked_ts.items():
        time_col = [c for c in df.columns if str(c).lower() == 'time'][0]
        df_sorted = df.copy()
        df_sorted['hours'] = [parse_time_to_hours(t) for t in df_sorted[time_col]]
        
        # Initial 0-10 min window
        initial_df = df_sorted[df_sorted['hours'] <= (10.0 / 60.0)]
        if len(initial_df) == 0:
            initial_df = df_sorted.iloc[:1]

        # 4-6 h window
        mid_df = df_sorted[(df_sorted['hours'] >= 4.0) & (df_sorted['hours'] <= 6.0)]
        if len(mid_df) == 0:
            mid_df = df_sorted.iloc[len(df_sorted)//2 : len(df_sorted)//2 + 2]

        reps_data = {r: [] for r in REPL_ROWS}
        for col_num in CONC_COLS:
            for r in REPL_ROWS:
                well_id = f"{r}{col_num}"
                od_init = initial_df[well_id].mean()
                od_mid = mid_df[well_id].mean()
                reps_data[r].append(od_mid - od_init)

        strain_data = np.array([reps_data[r] for r in REPL_ROWS])
        strain_data_df = pd.DataFrame(strain_data, index=REPL_ROWS, columns=UREA_LABELS)
        strain_data_df.to_csv(f'../ProcessedData/DeltaOD_{sheet_key.replace(" ", "_")}.csv', index=True)

        # Plot the data
        fig, ax = plt.subplots(figsize=(4, 3))
        mean_vals = np.mean(strain_data, axis=0)

        ax.axhline(0.0, color='lightgrey', linestyle=':', linewidth=1.2, zorder=1)

        for row_vals in strain_data:
            for x_i, val, col in zip(X_INDICES, row_vals, CONC_COLORS):
                ax.scatter(x_i, val, color=col, alpha=0.6, s=25, zorder=2)

        for x_i, val, col in zip(X_INDICES, mean_vals, CONC_COLORS):
            ax.scatter(x_i, val, color=col, s=70, edgecolor='black', linewidth=0.8, zorder=3)

        ax.set_xticks(X_INDICES)
        ax.set_xticklabels(UREA_LABELS)
        ax.set_ylim(-0.003, 0.013)
        ax.set_yticks(np.arange(-0.0025, 0.0125, 0.0025), labels=[f"{v:.4f}" for v in np.arange(-0.0025, 0.0125, 0.0025)])

        ax.set_xlabel("Urea Concentration (mM)", fontsize=12, fontweight='bold')
        ax.set_ylabel(r"$\Delta$ OD", fontsize=12, fontweight='bold')

        plt.tight_layout()
        plt.savefig("../Plots/DeltaOD_" + sheet_key.replace(" ", "-") + ".svg", dpi=300)
        plt.savefig("../Plots/DeltaOD_" + sheet_key.replace(" ", "-") + ".pdf", dpi=300)
        plt.close()

        plot3_data[sheet_key] = strain_data

    print("Pipeline completed successfully!")

if __name__ == "__main__":
    main()