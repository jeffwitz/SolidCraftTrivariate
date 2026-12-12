"""Read host wall times from the optional diagnostic build."""
from pathlib import Path
w=Path(__file__).parent
records={line.split()[0]:int(line.split()[1]) for line in (w/'bounds.txt').read_text().splitlines() if line.startswith(('start ','finish '))}
pairs=[]
for line in (w/'events').read_text().splitlines():
    t,label=line.split()
    t=int(t)
    label=label.removeprefix('clock-')
    if label=='certStart':
        pairs.append([t])
    elif label=='certEnd':
        pairs[-1].append(t)
    else:
        records[label]=t
keys='start edit edited serialize serialized presentation step timeline finish'.split()
for a,b in zip(keys,keys[1:]):
    print(a,b,(records[b]-records[a])/1e9)
print('total',(records['finish']-records['start'])/1e9)
print('verdict calls',len(pairs),'seconds',sum(b-a for a,b in pairs)/1e9)
