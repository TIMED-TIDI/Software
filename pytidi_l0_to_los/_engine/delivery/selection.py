"""Archived S0704 background-exposure export gate; no retrieval or flag changes."""
import numpy as np

POLICY = 's0704_background_omission_v1'
TELESCOPES = (45, 135, 225, 315)


def source_rows(packet, telescope, scan_table, shutter):
    packet,telescope,scan_table,shutter = map(np.asarray,(packet,telescope,scan_table,shutter))
    if any(a.ndim!=1 or len(a)!=len(packet) for a in (packet,telescope,scan_table,shutter)): raise ValueError('Expected equal row vectors')
    shutter=shutter.astype('S')
    if not np.isin(shutter,(b'O',b'C')).all(): raise ValueError('Unknown shutter state cannot be classified as background')
    closed=shutter==b'C'; order=np.argsort(packet,kind='stable'); unique,start,count=np.unique(packet[order],return_index=True,return_counts=True)
    if not np.all(count==4): raise ValueError('Four atmospheric telescope rows per exposure required')
    rows=order.reshape(-1,4)
    if not np.all(np.sort(telescope[rows],axis=1)==TELESCOPES): raise ValueError('Incomplete or repeated telescope group')
    if not np.all(scan_table[rows]==scan_table[rows[:,:1]]): raise ValueError('Conflicting exposure scan table')
    background=np.all(closed[rows],axis=1); special=(scan_table[rows[:,0]]>=34910)&(scan_table[rows[:,0]]<=34940)
    omitted=background&~special; keep=np.ones(len(packet),bool);keep[rows[omitted].reshape(-1)]=False
    return keep,dict(policy=POLICY,input_rows=len(packet),input_packets=len(unique),exported_rows=int(keep.sum()),exported_packets=int((~omitted).sum()),omitted_background_rows=int((~keep).sum()),omitted_background_packets=int(omitted.sum()),retained_special_closed_packets=int((background&special).sum()),source='Archived retrieveS0704/retrieve.F:1023-1033,1123-1129; ordinary all-four-closed backgrounds only')
