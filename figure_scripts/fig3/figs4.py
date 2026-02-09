import os
import glob
import matplotlib.pyplot as plt
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.image as mpimg
import re

def extract_number(filename):
    match = re.search(r'm_(\d+)\.png', filename)
    if match:
        return int(match.group(1))
    return 0


def load_data(folder, Hz, FW):

    data = np.loadtxt('%s/Hz_%dmT_FW_%g_illg.txt'%(folder, Hz, FW))  # or use delimiter=',' for CSV files

    time = data[:, 1]*1e9
    Q = data[:, -2]
    C = data[:, -1]/np.abs(data[0, -1])

    image_files = glob.glob('%s/Hz_%dmT_FW_%g/m_*.png'%(folder, Hz, FW))
    image_files.sort(key=extract_number)
    return image_files, Q, C

def combine_images():

    images, Q, C = load_data("left_down_detail", 3300, 2.8)

    fig, axes = plt.subplots(3, 8, figsize=(16, 8))
    for k, img_path in enumerate(images):
        j = k%8
        i = k//8
        img = mpimg.imread(img_path)
        print(img_path)

        axes[i, j].imshow(img)
        axes[i, j].axis('off')
        
        id =  extract_number(img_path)
        print(id)

        axes[i, j].text(0.0, 1.01, str(id)+' ps', 
            fontsize=10, 
            color='black', 
            transform=axes[i, j].transAxes, 
            bbox=dict(boxstyle='round,pad=0.3', 
                          facecolor='gray', 
                          alpha=0.3, 
                          edgecolor='white'))

        axes[i, j].text(0.12, -0.1, 'Q=%0.2f, C=%0.2f'%(Q[id], C[id]),
                 fontsize=10, 
                 color='black', 
                 transform=axes[i, j].transAxes,  
                )

    #plt.tight_layout()
    plt.subplots_adjust(wspace=0.05, hspace=0.1)
    plt.savefig('figs4.pdf', bbox_inches='tight')
    
    
if __name__ == "__main__":
    combine_images()
