#!/usr/bin/env python

import sys
import pandas as pd
import xml.etree.cElementTree as et

try:
    xml_file = sys.argv[1]
except:
    script = sys.argv[0].split('/')[-1]
    print(f'Usage: {script} TrackMate.xml')
    sys.exit(1)

#
# Extract spots from each frame of the tiff stack.
#
Frames = [
    elem
    for _, elem in et.iterparse(xml_file)
    if elem.tag == 'AllSpots'
]
Frames = Frames[0]

Spots = [
    (
        Spot.get('ID'),
        Spot.get('FRAME'),
        Spot.get('POSITION_X'),
        Spot.get('POSITION_Y'),
    )
    for Frame in Frames
    for Spot in Frame.iterfind('Spot')
]

Spots = pd.DataFrame(
    data=Spots,
    columns=[
        'Spot_ID',
        'Frame',
        'Position_X',
        'Position_Y',
    ]
)
Spots['Spot_ID'] = Spots.Spot_ID.astype(int)
Spots['Frame'] = Spots.Frame.astype(int)

#
# Extract assignments of spots to tracks.
#
Tracks = [
    elem
    for _, elem in et.iterparse(xml_file)
    if elem.tag == 'AllTracks'
]
Tracks = Tracks[0]

Edges = [
    (
        Track.get('TRACK_ID'),
        Edge.get(field),
    )
    for Track in Tracks
    for Edge in Track
    for field in [
        'SPOT_SOURCE_ID',
        'SPOT_TARGET_ID'
    ]
]

Edges = pd.DataFrame(
    data=Edges,
    columns=[
        'Track_ID',
        'Spot_ID'
    ]
)
Edges = Edges.astype(int)

#
# Merge spot and track tables.
#
Track_Spots = pd.merge(Edges, Spots, on='Spot_ID')
Track_Spots = Track_Spots.drop_duplicates()
Track_Spots = Track_Spots.sort_values(by=['Track_ID', 'Frame'])
Track_Spots = Track_Spots.reset_index(drop=True)

#
# Extract track metadata.
#
Track_Metadata = [Track.attrib
                  for Track in Tracks.iterfind('Track')]
Track_Metadata = pd.DataFrame(Track_Metadata)

#
# Write to disk.
#
assert xml_file.endswith('.xml')
basename = xml_file[:-len('.xml')]

Track_Spots.to_csv(basename + '.TrackSpots.tsv', sep='\t', index=None)
Track_Metadata.to_csv(basename + '.TrackMetadata.tsv', sep='\t', index=None)
