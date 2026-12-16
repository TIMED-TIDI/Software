"""Read authoritative flight bin definitions with explicit index provenance."""
import hashlib,operator
from pathlib import Path
from .white_calibration import BinDefinition
from .generate_xtk import sha

def load_definitions(index_path,required_table_ids):
    """Load requested modern tables; index descriptions are trailing metadata.

    The source uses only the first two index tokens and stops on its first ID
    match. Duplicate requested IDs require review here; a later entry is never
    silently preferred. Unrelated duplicate IDs do not block requested tables.
    """
    path=Path(index_path).resolve(); encoded=path.read_bytes(); index_hash=hashlib.sha256(encoded).hexdigest(); entries={}
    values=tuple(required_table_ids)
    try: requested=tuple(operator.index(value) for value in values)
    except TypeError as error: raise ValueError('Required bin table IDs must be integers') from error
    if any(isinstance(value,bool) for value in values): raise ValueError('Boolean bin table IDs are invalid')
    if not requested or len(requested)!=len(set(requested)): raise ValueError('Explicit unique required bin table IDs are needed')
    for number,line in enumerate(encoded.decode('ascii').splitlines(),1):
        line=line.strip()
        if not line or line.startswith('#'): continue
        values=line.split()
        if len(values)<2: raise ValueError(f'Invalid bin index row {number}')
        code=int(values[0]); filename=(path.parent/values[1]).resolve()
        if not filename.is_relative_to(path.parent): raise ValueError('Bin index points outside its supplied directory')
        entries.setdefault(code,[]).append(dict(path=filename,line=number,metadata=' '.join(values[2:])))
    missing=sorted(set(requested)-entries.keys())
    if missing: raise KeyError(f'Missing required bin table IDs: {missing}')
    definitions={}; files=[]; loaded_paths={}
    for code in requested:
        matches=entries[code]
        if len(matches)!=1: raise ValueError(f'Ambiguous requested bin table {code}; source first match is {matches[0]["path"].name}. Review explicitly rather than choosing a later revision')
        item=matches[0]; file=item['path']; raw=file.read_bytes(); digest=hashlib.sha256(raw).hexdigest(); header={}; widths=[]; gains=[]; discarded=0
        for number,line in enumerate(raw.decode('ascii').splitlines(),1):
            line=line.strip()
            if not line or line.startswith(';'): continue
            if line.startswith('.'):
                key,*value=line.split(maxsplit=1)
                if key.lower()=='.id' and key.lower() in header: raise ValueError('Duplicate bin definition ID declaration')
                header[key.lower()]=value[0] if value else ''; continue
            values=line.split()
            if len(values)!=3: raise ValueError(f'{file.name}:{number}: unsupported old/unknown bin format; expected width, gain, read/discard')
            width,gain=int(values[0]),int(values[1]); action=values[2].lower()
            if width<1 or not 1<=gain<=4 or action not in ('read','discard'): raise ValueError('Invalid modern bin command')
            if action=='read': widths.append(width); gains.append(gain)
            else: discarded+=1
        if int(header.get('.id',-1))!=code or not widths: raise ValueError('Bin file header ID disagrees with index or contains no read bins')
        definitions[code]=BinDefinition(code,tuple(widths),tuple(gains),file.name,digest); loaded_paths[file]=digest
        files.append(dict(table_id=code,file=file.name,relative_file=str(file.relative_to(path.parent)),sha256=digest,index_row=item['line'],header=header,read_bins=len(widths),read_widths=sorted(set(widths)),gain_indices=sorted(set(gains)),discard_entries=discarded))
    if sha(path)!=index_hash or any(sha(file)!=digest for file,digest in loaded_paths.items()): raise ValueError('Authoritative bin inputs changed while loading')
    report=dict(index=dict(file=path.name,sha256=index_hash),definitions=files,requested_ids=list(requested),unrequested_duplicate_ids={str(code):[item['path'].name for item in items] for code,items in entries.items() if len(items)>1 and code not in requested},gain_convention='engineering indices 1..4 as supplied',index_policy='first two tokens used; trailing descriptions retained; requested duplicates refused',physical_layout_inferred=False)
    return definitions,report
