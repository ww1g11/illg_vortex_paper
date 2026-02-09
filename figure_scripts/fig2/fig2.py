import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl
from matplotlib.patches import Patch


mpl.rcParams['font.family'] = 'Arial'
mpl.rcParams['font.size'] = 12 
mpl.rcParams['axes.linewidth'] = 1.0 


color_scheme_4states = [
    '#f0f4ff',  
    '#b5d0e8', 
    '#757bbd', 
    '#88419d'  
]

color_scheme_2states = [
    '#e0eaf7', 
    '#9060b3'  
]

cmap_4states = mpl.colors.ListedColormap(color_scheme_4states)
cmap_2states = mpl.colors.ListedColormap(color_scheme_2states)


bounds_4states = [0.5, 1.5, 2.5, 3.5, 4.5]
bounds_2states = [0.5, 1.5, 2.5]  

norm_4states = mpl.colors.BoundaryNorm(bounds_4states, cmap_4states.N)
norm_2states = mpl.colors.BoundaryNorm(bounds_2states, cmap_2states.N)


state_labels_4states = ['CCW Down', 'CCW Up', 'CW Down', 'CW Up', "CCW", "CW"]


fig, axes = plt.subplots(2, 2, figsize=(8, 6))


Hzs = np.arange(1000, 5100, 100) * 0.001 
fws = np.arange(1, 4.02, 0.02)           


data_down = np.load("left_down.npy")
data_up = np.load("left_up.npy")

print(f"left_down.npy shape: {data_down.shape}")
print(f"left_up.npy shape: {data_up.shape}")


data_down_2states = np.where((data_down == 1) | (data_down == 2), 1, 2)
print(data_down_2states)
data_up_2states = np.where((data_up == 1) | (data_up == 2), 1, 2)

ax = axes[0, 0]
im1 = ax.imshow(data_down, 
                extent=[fws[0], fws[-1], Hzs[0], Hzs[-1]],
                origin='lower',
                aspect='auto',
                cmap=cmap_4states,
                norm=norm_4states,
                interpolation=None)

#ax.set_xlabel('FWHM (ps)', labelpad=8)
ax.set_ylabel('Hz (T)', labelpad=8)
#ax.set_xticks([1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0])
ax.set_yticks([1, 2, 3, 4, 5])
ax.grid(True, which='major', linestyle='--', linewidth=0.5, alpha=0.3, color='gray')


ax = axes[0, 1]
im3 = ax.imshow(data_down_2states, 
                extent=[fws[0], fws[-1], Hzs[0], Hzs[-1]],
                origin='lower',
                aspect='auto',
                cmap=cmap_2states,
                norm=norm_2states,
                interpolation=None)

#ax.set_xlabel('FWHM (ps)', labelpad=8)
#ax.set_ylabel('Hz (T)', labelpad=8)
#ax.set_xticks([1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0])
#ax.set_yticks([1, 2, 3, 4, 5])
ax.grid(True, which='major', linestyle='--', linewidth=0.5, alpha=0.3, color='gray')
gamma = 1.76e11
constant = np.sqrt(np.pi * np.log(2)) / gamma*1e12
tau_values = np.linspace(1.7, 4, 100) 
Hz_curve = constant / tau_values
ax.plot(tau_values, Hz_curve, 'r--', linewidth=2, label=r'Analytical')
ax.legend()

ax = axes[1, 0]
im2 = ax.imshow(data_up, 
                extent=[fws[0], fws[-1], Hzs[0], Hzs[-1]],
                origin='lower',
                aspect='auto',
                cmap=cmap_4states,
                norm=norm_4states,
                interpolation=None)


ax.set_xlabel('FWHM (ps)', labelpad=8)
ax.set_ylabel('Hz (T)', labelpad=8)
#ax.set_xticks([1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0])
ax.set_yticks([1, 2, 3, 4, 5])
ax.grid(True, which='major', linestyle='--', linewidth=0.5, alpha=0.3, color='gray')


ax = axes[1, 1]
im4 = ax.imshow(data_up_2states, 
                extent=[fws[0], fws[-1], Hzs[0], Hzs[-1]],
                origin='lower',
                aspect='auto',
                cmap=cmap_2states,
                norm=norm_2states,
                interpolation=None)
ax.plot(tau_values, Hz_curve, 'r--', linewidth=2, label=r'Analytical')
ax.legend()

ax.set_xlabel('FWHM (ps)', labelpad=8)
#ax.set_ylabel('Hz (T)', labelpad=8)
#ax.set_xticks([1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0])
#ax.set_yticks([1, 2, 3, 4, 5])
ax.grid(True, which='major', linestyle='--', linewidth=0.5, alpha=0.3, color='gray')


legend_elements_4states = [Patch(facecolor=color_scheme_4states[i] if i<4 else color_scheme_2states[i-4], 
                                 edgecolor='black', 
                                 label=state_labels_4states[i]) for i in range(6)]



fig.legend(handles=legend_elements_4states, 
           loc='upper center', 
           bbox_to_anchor=(0.52, 0.98),
           ncol=6, 
           frameon=True,
           fancybox=True,
           shadow=False,
           borderpad=0.3,
           fontsize=10,
           edgecolor='black')


plt.tight_layout(rect=[0, 0, 1, 0.95]) 


plt.savefig('phase_diagrams.svg', dpi=600, bbox_inches='tight')
