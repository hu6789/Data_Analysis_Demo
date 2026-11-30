"""Descriptive audit of EV1 observations registered by DA."""
import json
import statistics
import sys
from collections import defaultdict
from pathlib import Path


root = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(root))
from history_update.update import read_evidence


history = Path(sys.argv[1]) if len(sys.argv) > 1 else root / 'history_krebs'
states = ('unassigned', 'nucleosome', 'unbound', 'PIC', 'PIC.polII', 'polII')
groups = defaultdict(dict)
for path in (history / 'evidence').glob('*.json'):
    record = read_evidence(path.stem, history_dir=history)
    fields = record.get('fields', {})
    if record['kind'] != 'observation' or fields.get('quantity') != 'promoter_state_frequency_SMF':
        continue
    if fields.get('context_id') != 'K25_mouse_TKO_mESC_EV1':
        continue
    transcript = fields['transcript_id']
    state = fields['state']
    if state in groups[transcript]:
        raise ValueError(f'Duplicate observation: {transcript}, {state}')
    groups[transcript][state] = record['value']

complete = [values for values in groups.values() if set(values) == set(states)]
print('Transcripts:', len(groups))
print('Complete six-state distributions:', len(complete))
print('Sum-to-100 failures:', sum(abs(sum(row.values()) - 100) > 1e-8 for row in complete))
if len(complete) != 6122 or len(groups) != 6122:
    raise ValueError('EV1 coverage differs from the original table')
print('state\tmean (%)\tmedian (%)\tzero observations')
for state in states:
    values = [row[state] for row in complete]
    print(state, f'{statistics.mean(values):.4f}', f'{statistics.median(values):.4f}',
          sum(value == 0 for value in values), sep='\t')
