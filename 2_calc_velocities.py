#!/usr/bin/env python

import sys
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

from scipy.stats import linregress
from numpy.polynomial.polynomial import polyfit

try:
    xml_file = sys.argv[1]
except:
    script = sys.argv[0].split('/')[-1]
    print(f'Usage: {script} TrackMate.xml')
    #sys.exit(1)
    xml_file = '/Volumes/Delphium/Arq/Microscopy/2022 - Treadmilling/2022.02.04 bWM99 CH 15uM IPTG TIRF/test - bWM99 CH 15uM IPTG TIRF 002/NoSubpixel/bWM99 CH 15uM IPTG TIRF 002 NoSubpixel.xml'

#
# Load track data.
#
assert xml_file.endswith('.xml')
basename = xml_file[:-len('.xml')]

spots = pd.read_table(basename + '.TrackSpots.tsv')
tracks = pd.read_table(basename + '.TrackMetadata.tsv', index_col='TRACK_ID')

#
# Functions.
#
def get_rel_traj(spots, track_id):
    '''
    Extract a trajectory relative to its starting point.
    '''
    xy = spots.loc[spots.Track_ID == track_id, ['Position_X', 'Position_Y']]
    xy = xy.values
    xy -= xy[0]
    return xy

def calc_MSD(X, tau):
    '''
    Calculate the Mean Squared Displacement along a 2D curve X for a given tau.

    *X* must be an Nx2 matrix, with N > 2 points.
    *tau* must be between 1 and N-1.
    '''
    assert X.shape[0] > 2
    assert X.shape[1] == 2
    assert 0 < tau < len(X), 'invalid tau'

    deltas = X[tau:] - X[:-tau]
    dists = np.linalg.norm(deltas, axis=1)
    return np.mean(dists**2)

def calc_MSD_vs_Tau(X):
    '''
    Given a single trajectory:
     - find an appropriate range of taus
     - calculate the MSD for each tau
    '''
    assert X.shape[0] > 2
    assert X.shape[1] == 2

    global tau_max

    Taus = np.arange(1, tau_max + 1)
    MSDs = np.array([calc_MSD(X, tau) for tau in Taus])

    return Taus, MSDs

def trim_leading_zeros(XY):
    assert np.abs(XY).max() > 0
    first_nonzero = np.where(XY.sum(axis=1) != 0)[0][0]
    return XY[first_nonzero - 1:]

def get_sign(a, b):
    if a < b: return 1
    if a == b: return 0
    if a > b: return -1

def find_longest_monotone_subsequence_2D(X, Y):

    seqs = []

    for i in range(len(X) - 1):
        sXa = get_sign(X[i], X[i+1])
        sYa = get_sign(Y[i], Y[i+1])

        final_char_offset = 1

        for j in range(i, len(X) - 1):

            sXb = get_sign(X[j], X[j+1])
            sYb = get_sign(Y[j], Y[j+1])

            if sXb == 0 and sYb == 0:
                # Keep scanning.
                continue

            if sXb != 0:
                if sXa == 0:
                    # Overwrite original sign.
                    sXa = sXb
                elif sXa != sXb:
                    # Sign change. Terminate the current sequence.
                    final_char_offset = 0
                    break

            if sYb != 0:
                if sYa == 0:
                    # Overwrite original sign.
                    sYa = sYb
                elif sYa != sYb:
                    # Sign change. Terminate the current sequence.
                    final_char_offset = 0
                    break

        seqs.append((i, j + final_char_offset))

    seqs.sort(key=lambda x: x[1] - x[0], reverse=True)

    return seqs[0]

def trim_non_monotone_points(XY):
    assert XY.shape[0] > 2
    assert XY.shape[1] == 2

    X, Y = XY.T
    a, b = find_longest_monotone_subsequence_2D(X, Y)
    return XY[a:b+1]

def save_debug_plots(xy, displacement, m, rsquared, velocity):

    # Prepare figure.
    plt.close('all')
    fig = plt.figure(figsize=(16, 4))
    axes = fig.subplots(nrows=1, ncols=3)

    # Plot trajectory.
    ax = axes[0]
    ax.plot(*xy.T)
    for n, pos in enumerate(xy):
        ax.text(*pos, str(n))
    ax.set_xlabel('X')
    ax.set_ylabel('Y')
    ax.set_title(f'Trajectory {track_id}')

    ax.set_xlim(-.4, .4)
    ax.set_ylim(-.4, .4)

    msg = f'N = {len(xy)}'
    msg += f'\n{1000*displacement:.0f} nm'
    ax.text(.99, .01, msg,
            horizontalalignment='right',
            verticalalignment='bottom',
            transform=ax.transAxes)

    # Plot linear fit.
    fit_max = np.log(max(Taus.max(), MSDs.max()))
    x = np.linspace(0, fit_max, 100)
    y = m * x + b

    ax = axes[1]
    ax.plot(np.log(Taus), np.log(MSDs))
    ax.plot(x, y)
    ax.set_xlabel('log(Tau)')
    ax.set_ylabel('log(MSD)')
    ax.set_title(f'{m:.06f} x + {b:.06f}')

    ax.set_ylim(-7, -2)

    msg = f'm = {m:.04f}'
    msg += f'\nr2 = {rsquared:.04f}'
    ax.text(.99, .01, msg,
            horizontalalignment='right',
            verticalalignment='bottom',
            transform=ax.transAxes)

    # Plot quadratic fit.
    fit_max = max(Taus.max(), MSDs.max())
    x = np.linspace(1, fit_max, 100)
    y = coeffs[0] + coeffs[1] * x + coeffs[2] * x**2

    ax = axes[2]
    ax.plot(Taus, MSDs)
    ax.plot(x, y)
    ax.set_xlabel('Tau')
    ax.set_ylabel('MSD')
    ax.set_title(f'{coeffs[2]:.06f} x**2 + {coeffs[1]:.06f} x + {coeffs[0]:.06f}')

    ax.set_ylim(0, None)

    msg = f'{velocity:.01f} nm/s'
    ax.text(.99, .01, msg,
            horizontalalignment='right',
            verticalalignment='bottom',
            transform=ax.transAxes)

    fig.tight_layout()

    global basename
    plt.savefig(f'{basename}.Track_{track_id:04d}.png')

# Global constants.
min_track_length = 10
min_displacement = .10
min_slope = 1.2
min_rsquared = .95
tau_max = 7

results = []

for track_id in tracks.index:

    print(f'Processing track {track_id}')

    # Filter on track properties.
    if tracks.loc[track_id].NUMBER_SPOTS < min_track_length: continue
    if tracks.loc[track_id].TRACK_DISPLACEMENT < min_displacement: continue

    # Load a trajectory.
    xy = get_rel_traj(spots, track_id)
    xy = trim_leading_zeros(xy)
    xy = trim_non_monotone_points(xy)

    # Filter on trajectory features.
    displacement = np.linalg.norm(xy[-1])
    if displacement < min_displacement: continue
    if len(xy) < min_track_length: continue

    # Calculate MSD vs Tau.
    Taus, MSDs = calc_MSD_vs_Tau(xy)

    # Fit line to log(MSD) vs log(Tau).
    m, b, rvalue, *args = linregress(np.log(Taus), np.log(MSDs))
    rsquared = rvalue ** 2

    # Filter on log-log fit.
    if m < min_slope: continue
    if rsquared < min_rsquared: continue

    # Fit a quadratic to MSD vs Tau.
    coeffs = polyfit(Taus, MSDs, deg=2)

    # Filter on quadratic fit.
    if coeffs[2] < 0: continue

    # Calculate velocity in nm/s.
    velocity = np.sqrt(coeffs[2]) * 1000

    results.append({
        'track_id': track_id,
        'trimmed_track_length': len(xy),
        'displacement': displacement,
        'log-log slope': m,
        'rsquared': rsquared,
        'velocity': velocity,
    })

    save_debug_plots(xy, displacement, m, rsquared, velocity)

Results = pd.DataFrame(results)
Results.to_csv(basename + '.Velocities.tsv', sep='\t', index=None)
