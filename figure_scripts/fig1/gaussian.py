import numpy as np
import matplotlib.pyplot as plt

t = np.linspace(-5, 10, 1000)
sigma = 0.5
gaussian = 0.5*np.exp(-t**2 / (2*sigma**2))

plt.figure(figsize=(8, 5))

plt.plot(t, gaussian, '-', linewidth=10)

plt.axis('off')

plt.savefig('gaussian.svg')