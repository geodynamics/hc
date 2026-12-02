#!/usr/bin/env python3
"""
Normalized response kernels for surface and CMB dynamic topography,
gravity, and the gravity/topography ratio, for an isoviscous mantle and
for a mantle with a low viscosity upper mantle, computed with hc -pk
(free slip at the surface and the CMB).

usage: plot_kernel_figure.py [hc binary] [prem file] [output prefix]

The kernels written by hc -pk (see README.md of hc, Kernels) are used as

  surface topography    -K_S      (-1 for a fully compensated shallow load)
  CMB topography         K_C
  gravity                K_N      (free air gravity normalized by its value
                                   for an uncompensated surface load; for
                                   l >= 2 this is the same as the geoid kernel)
  gravity/topography     K_N / (-K_S)

Setup: density layers every 50 km (25 ... 2875 km depth), degrees 2 ... 31,
hc defaults otherwise (incompressible, constant gravity). Viscosity:
isoviscous, and eta/eta_0 = 10 above 100 km, 0.1 from 100 to 660 km, and
10 below 660 km. The discrete colormaps were sampled from the colorbars
of the original figure (made by T. Becker, kernels computed by
B. Steinberger).

Runs in the current directory, writes dens_kernel.ab, visc.iso,
visc.lvum, the hc output in iso/ and lvum/, and prefix.png, prefix.pdf.
"""
import os
import subprocess
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm, ListedColormap
from matplotlib.ticker import AutoMinorLocator
from matplotlib.patches import Rectangle

hc = sys.argv[1] if len(sys.argv) > 1 else 'hc'
prem = sys.argv[2] if len(sys.argv) > 2 else 'prem/prem.dat'
prefix = sys.argv[3] if len(sys.argv) > 3 else 'kernel_figure'

RE_KM = 6371.0087714	# hc's Earth radius for prem/prem.dat
LMAX = 31
DZ = 50.0		# density layer spacing [km]
Z660 = 660.0
ZCMB = 2891.0


def write_inputs():
    """density layers (zero coefficients) and the two viscosity profiles"""
    z = np.arange(DZ / 2, 2880.0, DZ)
    with open('dens_kernel.ab', 'w') as f:
        f.write('%i\n' % len(z))
        for d in z[::-1]:
            f.write('%.3f %i\n' % (d, LMAX))
            for i in range((LMAX + 1) * (LMAX + 2) // 2):
                f.write('0 0\n')
    rcmb = 0.5462
    # radius of the bottom of each layer, viscosity [Pa s], eta_0 = 1e21
    profiles = {'iso': [(rcmb, 1e21)],
                'lvum': [(rcmb, 1e22), (1 - 660 / RE_KM, 1e20), (1 - 100 / RE_KM, 1e22)]}
    for name, rows in profiles.items():
        with open('visc.' + name, 'w') as f:
            for r, v in rows:
                f.write('%.6f %g\n' % (r, v))
    return profiles


def run_hc(name):
    """hc -pk with free slip, in directory name"""
    os.makedirs(name, exist_ok=True)
    cmd = [hc, '-dens', '../dens_kernel.ab', '-dshs', '-vf', '../visc.' + name,
           '-prem', os.path.abspath(prem), '-fs', '-pk']
    subprocess.run(cmd, cwd=name, check=True, stdout=subprocess.DEVNULL,
                   stderr=subprocess.DEVNULL)


def read_kernel(fname):
    """depth [km], thickness [km], K[layer, l-1] for l = 1 ... lmax,
    sorted by increasing depth (the files list the layers bottom up)"""
    with open(fname) as f:
        n, lmax = [int(x) for x in f.readline().split()]
        d = np.loadtxt(f).reshape(n, lmax + 2)
    d = d[np.argsort(d[:, 0])]
    return d[:, 0], d[:, 1], d[:, 2:]


def viscosity_profile(rows):
    """depth and eta/eta_0 for a step plot, from the surface down;
    rows are (radius of the layer bottom, viscosity) from the CMB up"""
    zbottom = [(1 - r) * RE_KM for r, v in rows]
    zbottom[0] = ZCMB
    eta = [v / 1e21 for r, v in rows]
    zz = []
    ee = []
    for i in range(len(rows) - 1, -1, -1):
        ztop = 0.0 if i == len(rows) - 1 else zbottom[i + 1]
        zz += [ztop, zbottom[i]]
        ee += [eta[i], eta[i]]
    return np.array(zz), np.array(ee)


# discrete colors (one per bin, low to high) sampled from the colorbars
# of the original figure (made by T. Becker, kernels computed by
# B. Steinberger)
TOPO = ['#29386a', '#274d81', '#2e619e', '#4272bc', '#6985d4', '#9197e4',
        '#afaaee', '#c2bdf3', '#d3cff6', '#e4e2fa', '#f7f6fd']	# -1.1...0, 0.1
GRAV = ['#021c67', '#023074', '#034481', '#08588e', '#1f709d', '#4289af',
        '#6aa4c1', '#92bdd2', '#bbd6e3', '#e0e6e9', '#eeddd3', '#e6c5b1',
        '#dcab8f', '#d29370', '#c87c51', '#be6634', '#ae4b17', '#932f06',
        '#7a1a06', '#640807']					# -0.5...0.5, 0.05
RATIO = ['#07359a', '#0e3e9d', '#1445a1', '#184da4', '#1b54a8', '#1d5cab',
         '#2063ae', '#226ab1', '#2471b4', '#2678b7', '#297fba', '#2c85bd',
         '#2f8cbf', '#3292c2', '#3799c5', '#3ca1c8', '#41a7cb', '#48afcd',
         '#50b6d0', '#59bdd2', '#62c4d4', '#6dccd6', '#78d2d7', '#83d8d7',
         '#8eddd7', '#99e2d6', '#a3e5d3', '#ade8d0', '#b5eacc', '#bdeac6',
         '#c1eac2', '#cbbc60', '#b68c32', '#a2621c', '#8c360a']	# -6...1, 0.2


def colormaps():
    topo = ListedColormap(TOPO)
    topo.set_under('#2b2457')
    grav = ListedColormap(GRAV)
    grav.set_under(GRAV[0])
    grav.set_over(GRAV[-1])
    ratio = ListedColormap(RATIO)
    ratio.set_under(RATIO[0])
    ratio.set_over(RATIO[-1])
    return topo, grav, ratio


def panel(ax, z, dz, field, cmap, levels, extend, title, cbticks, ylabel_right=False):
    l_edges = np.arange(1.5, LMAX + 1.0)
    z_edges = np.concatenate([[0.0], z + dz / 2])
    z_edges[-1] = ZCMB
    norm = BoundaryNorm(levels, cmap.N)
    pc = ax.pcolormesh(l_edges, z_edges, field[:, 1:], cmap=cmap, norm=norm)
    ax.axhline(Z660, color='k', ls='--', lw=0.8)
    ax.set_xlim(1.5, LMAX + 0.5)
    ax.set_ylim(ZCMB, 0)
    ax.set_xticks(np.arange(4, 29, 4))
    ax.xaxis.set_minor_locator(AutoMinorLocator(4))
    ax.yaxis.set_minor_locator(AutoMinorLocator(5))
    ax.tick_params(which='both', direction='in', top=True)
    ax.set_xlabel('degree l')
    ax.set_title(title)
    ax.set_yticks(np.arange(0, 2600, 500))
    ax.tick_params(labelleft=False, right=True)
    box = Rectangle((0.64, 0.14), 0.34, 0.53, transform=ax.transAxes,
                    facecolor='#f4f4f4', edgecolor='none', alpha=0.9, zorder=3)
    ax.add_patch(box)
    cax = ax.inset_axes([0.68, 0.18, 0.06, 0.45])
    cax.set_zorder(4)
    cb = plt.colorbar(pc, cax=cax, ticks=cbticks, extend=extend)
    cb.ax.tick_params(labelsize=7)
    cax.patch.set_facecolor('white')
    if ylabel_right:
        ax.tick_params(labelright=True)
        ax.yaxis.set_label_position('right')
        ax.set_ylabel('depth [km]')


def main():
    profiles = write_inputs()
    for name in profiles:
        run_hc(name)
    topo, grav, ratio = colormaps()
    plt.rcParams['font.family'] = 'serif'
    plt.rcParams['mathtext.fontset'] = 'dejavuserif'
    fig, axes = plt.subplots(2, 5, figsize=(13, 9.2))
    letters = 'abcdefghij'
    for row, name in enumerate(['iso', 'lvum']):
        z, dz, kn = read_kernel(name + '/geoidk.dat')
        _, _, ks = read_kernel(name + '/rtrack_surf.dat')
        _, _, kc = read_kernel(name + '/rtrack_cmb.dat')
        tsurf = -ks
        with np.errstate(divide='ignore', invalid='ignore'):
            rat = kn / tsurf
        ax = axes[row, 0]
        zz, ee = viscosity_profile(profiles[name])
        ax.plot(ee, zz, 'b', lw=2.5)
        ax.set_xscale('log')
        ax.set_xlim(0.05, 50)
        ticks = [0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50]
        ax.set_xticks(ticks)
        ax.set_xticklabels(['%g' % t for t in ticks], fontsize=7)
        ax.minorticks_off()
        ax.set_ylim(ZCMB, 0)
        ax.set_yticks(np.arange(0, 2600, 500))
        ax.yaxis.set_minor_locator(AutoMinorLocator(5))
        ax.tick_params(which='both', direction='in', top=True, right=True)
        ax.set_ylabel('depth [km]')
        ax.set_xlabel(r'$\eta/\eta_0$')
        ax.set_title('%s) viscosity' % letters[5 * row])
        panel(axes[row, 1], z, dz, tsurf, topo, np.linspace(-1.1, 0.0, 12), 'min',
              '%s) surface topography' % letters[5 * row + 1], [0, -0.5, -1])
        panel(axes[row, 2], z, dz, kc, topo, np.linspace(-1.1, 0.0, 12), 'min',
              '%s) CMB topography' % letters[5 * row + 2], [0, -0.5, -1])
        panel(axes[row, 3], z, dz, kn, grav, np.linspace(-0.5, 0.5, 21), 'both',
              '%s) gravity' % letters[5 * row + 3], [-0.5, -0.25, 0, 0.25, 0.5])
        panel(axes[row, 4], z, dz, rat, ratio, np.linspace(-6.0, 1.0, 36), 'both',
              '%s) gravity / topography' % letters[5 * row + 4], list(range(1, -7, -1)),
              ylabel_right=True)
    fig.tight_layout()
    fig.savefig(prefix + '.png', dpi=150)
    fig.savefig(prefix + '.pdf')


if __name__ == '__main__':
    main()
