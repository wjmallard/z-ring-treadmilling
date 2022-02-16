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

#
# Load track data.
#
stats = None

for xml_file in xml_files:

    assert xml_file.endswith('.xml')
    basename = xml_file[:-len('.xml')]

    df = pd.read_table(basename + '.Velocities.tsv')

    if stats is None:
        stats = df
    else:
        stats = stats.append(df)

plt.hist(stats.velocity)
plt.xlabel('Velocity [nm/s]')
plt.ylabel('Count')
plt.savefig('Velocity.png')
