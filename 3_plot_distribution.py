#!/usr/bin/env python

import sys
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

try:
    xml_files = sys.argv[1:]
    assert len(xml_files) > 0
except:
    script = sys.argv[0].split('/')[-1]
    print(f'Usage: {script} TrackMate.xml')
    print('Specify multiple XML files to aggregate results.')
    sys.exit(1)

stats = None

for xml_file in xml_files:

    print(xml_file)

    assert xml_file.endswith('.xml')
    basename = xml_file[:-len('.xml')]

    df = pd.read_table(basename + '.Velocities.tsv')

    if stats is None:
        stats = df
    else:
        stats = stats.append(df)

plt.hist(stats.velocity, range=(0, 60), bins=24)
plt.xlabel('Velocity [nm/s]')
plt.ylabel('Count')

condition = xml_file.split('/')[-1].rsplit(' 0', 1)[0]
plt.title(condition)

plt.xlim(0, 60)

ax = plt.gca()
msg = f'N = {len(stats)}'
msg += f'\nmean = {np.mean(stats.velocity):.01f} nm/s'
msg += f'\nmedian = {np.median(stats.velocity):.01f} nm/s'
ax.text(.99, .99, msg,
        horizontalalignment='right',
        verticalalignment='top',
        transform=ax.transAxes)

outfile = xml_file.rsplit('/', 1)[0] + '/Velocity.png'
plt.savefig(outfile)
