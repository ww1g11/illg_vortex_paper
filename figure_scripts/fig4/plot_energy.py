import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl
from matplotlib.patches import ConnectionPatch
import os

# Set up aesthetics
mpl.rcParams['font.family'] = 'Arial'
mpl.rcParams['font.size'] = 10
mpl.rcParams['axes.linewidth'] = 1.0

def load_data(fwhm, Hz):
    FW = fwhm
    filename = '../fig3/left_up_detail/Hz_%gmT_FW_%g_illg.txt' % (Hz, FW)
    
    if not os.path.exists(filename):
        return None, None
    
    try:
        data = np.loadtxt(filename)
        time = data[:, 1] * 1e9 
        energy = data[:, 2] / 1.602176565e-19*0.001
        
        return time, energy
        
    except Exception as e:
        return None, None

def plot_combined_Q_with_inset():
    data_pairs = [
        (4000, 1.5),  # Hz=4000mT, FW=1.5ps
        (4000, 2.6),
        (4000, 3.4)   # Hz=4000mT, FW=3.4ps
    ]
    
    fig = plt.figure(figsize=(6, 4), dpi=150)
    
    
    ax_main = plt.subplot(1, 1, 1)
    
    colors = ['#1f77b4', '#ff7f0e', '#2ca02c', '#d62728']  
    

    all_times = []
    all_Qs = []
    
    for idx, (hz, fwhm) in enumerate(data_pairs):
        time, Q = load_data(fwhm, hz)
        
        if time is not None and Q is not None:
            line = ax_main.plot(time, Q, 
                               linewidth=2.0, 
                               color=colors[idx],
                               label=f'{fwhm} ps')
            
            all_times.append(time)
            all_Qs.append(Q)
    
    if all_times:
        max_time = max([t.max() for t in all_times if len(t) > 0])
        ax_main.set_xlim(0, max_time * 1.02)

    
    ax_main.grid(True, alpha=0.3, linestyle=':', linewidth=0.5)
    
    ax_main.axhline(y=0, color='gray', linestyle=':', alpha=0.5, linewidth=0.8)
    ax_main.set_xlabel('Time (ns)', fontsize=12, labelpad=8)
    ax_main.set_ylabel('Total Energy (keV)', fontsize=12, labelpad=8)
    
    ax_main.legend(fontsize=11, loc='center right', framealpha=0.9, title='FWHM', title_fontsize=12)
        
    ax_inset = fig.add_axes([0.28, 0.25, 0.4, 0.4])  # [left, bottom, width, height]

    for idx, (hz, fwhm) in enumerate(data_pairs):
        time, Q = load_data(fwhm, hz)
        
        if time is not None and Q is not None:
            mask = time <= 0.02
            if np.any(mask):
                ax_inset.plot(time[mask]*1000, Q[mask], 
                              '.-',
                            linewidth=2.0, 
                            color=colors[idx],
                            label=f'FWHM={fwhm}ps')
    
   
    ax_inset.set_xlim(0, 20)

    ax_inset.grid(True, alpha=0.3, linestyle=':', linewidth=0.5)
    ax_inset.axhline(y=0, color='gray', linestyle=':', alpha=0.5, linewidth=0.8)
    
    ax_inset.set_xlabel('Time (ps)', fontsize=9)
    ax_inset.set_ylabel('Total Energy (keV)', fontsize=9)
    
    ax_inset.tick_params(axis='both', which='major', labelsize=8)
    
    ax_main.axvspan(0, 0.02, alpha=0.3, color='gray')
    
    con = ConnectionPatch(
        xyA=(0.01, -0.0), coordsA=ax_main.transData,
        xyB=(0.01, 0.5), coordsB=ax_inset.transData,
        arrowstyle="->", shrinkA=5, shrinkB=5,
        mutation_scale=20, fc="gray", alpha=0.6
    )
    fig.patches.append(con)

    plt.savefig('energy.pdf', 
               dpi=300, 
               transparent=False,
               bbox_inches='tight',
               facecolor='white')
    
    plt.close(fig)
    return True

if __name__ == "__main__":
    plot_combined_Q_with_inset()
