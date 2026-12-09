renato basin panel
Python 3 with NumPy, SciPy and Matplotlib.
Run: python renato_basins.py
The five NPZ files contain the original plotting grids, x, z and c.
The script reproduces the PDF and PNG (500 dpi) from those grids.
Classes: 0 escape, 1 positive stable equilibrium, 2 negative stable
equilibrium, 3 non-convergence in the original integration window
(plotted as the chaotic attractor basin in accordance with the manuscript),
4 numerical escape, 5 unresolved/other (gray; includes axial grid points).
One r=15 point is reclassified from class 3 to 1 after the additional
integration coded in the script, as in the preceding panel.
