"""Source-based tmL0Reader primitives; operational HK decoding needs its table."""
from dataclasses import dataclass
from pathlib import Path
import struct
import numpy as np

@dataclass(frozen=True)
class Field:
    mnemonic: str
    offset: int
    width: int
    signed: bool
    coefficients: tuple
    output: str
    units: str
    false_label: str
    true_label: str


def load_definition(path):
    """Use row order/widths, never parameter IDs, for MSB-first offsets."""
    fields = []; offset = 0; seen = set()
    for line_number, line in enumerate(Path(path).read_text().splitlines(), 1):
        if not line or line.startswith(' '): break  # source end-of-spreadsheet rule
        cols = line.split('\t')
        if len(cols) != 38: raise ValueError(f'Expected 38 columns at line {line_number}')
        name = cols[4].strip(); width = int(cols[6])
        if not name or name in seen: raise ValueError(f'Missing/duplicate mnemonic at line {line_number}')
        if not 1 <= width <= 32: raise ValueError(f'Unsupported width {width}')
        output = cols[37].strip()
        if output not in ('float', 'boolean', 'dec_int', 'hex_int', 'hex_long', 'cuc_time'): raise ValueError(f'Unsupported output {output}')
        if output == 'boolean' and width != 1: raise ValueError('Only one-bit booleans supported')
        coeff = tuple(float(v.strip() or 0) for v in cols[13:19])
        if not np.isfinite(coeff).all(): raise ValueError('Nonfinite conversion coefficient')
        fields.append(Field(name, offset, width, 'unsigned' not in cols[7] and width != 1, coeff, output, cols[8].strip(), cols[9].strip(), cols[10].strip()))
        seen.add(name); offset += width
    if not fields: raise ValueError('Empty definition')
    return tuple(fields)


def decode_payload(payload, fields, tags=None):
    """Payload excludes the ten-byte TIDI packet header. Explicit field metadata required."""
    lookup = {f.mnemonic: f for f in fields}; requested = list(lookup) if tags is None else list(tags)
    unknown = set(requested)-set(lookup)
    if unknown: raise KeyError(f'Undefined telemetry tags: {sorted(unknown)}')
    size = len(payload)*8; packed = int.from_bytes(payload, 'big'); result = {}
    for name in requested:
        f = lookup[name]
        if f.offset+f.width > size: raise ValueError(f'Packet truncated at {name}')
        raw = (packed >> (size-f.offset-f.width)) & ((1 << f.width)-1)
        if f.signed and raw & (1 << (f.width-1)): raw -= 1 << f.width
        if f.width == 1: engineering = raw  # source passes boolean raw bit; labels do not invert it
        else:
            value = f.coefficients[0]; power = float(raw)
            for coefficient in f.coefficients[1:]: value += coefficient*power; power *= raw
            engineering = float(np.float32(value)) if f.output == 'float' else int(value)
            if not np.isfinite(engineering): raise ValueError(f'Nonfinite converted value for {name}')
        result[name] = dict(raw=raw, engineering=engineering)
    return result


def read_directory(path):
    """Read 12-byte directory entries and validate every referenced packet header.

    Directory CRC is retained but not certified: Calc_CRC implementation is external.
    Cross-checks reject structural corruption without claiming CRC validation.
    """
    with Path(path).open('rb') as stream:
        header = stream.read(512)
        if len(header) != 512: raise ValueError('Truncated TL0 header')
        offset, length = struct.unpack_from('>II', header, 20)
        if offset < 512 or length < 14 or (length-14) % 12: raise ValueError('Invalid directory framing')
        stream.seek(offset); block = stream.read(length)
        corrected = False
        if len(block)==length-1 and offset>512:
            stream.seek(offset-1); candidate=stream.read(length)
            if candidate[:12]==bytes.fromhex('2bd4'*6):
                offset-=1; block=candidate; corrected=True
        if len(block) != length or block[:12] != bytes.fromhex('2bd4'*6): raise ValueError('Invalid directory marker/length')
        entries = []
        for start in range(12, length-2, 12):
            kind, sec, cs, position, packet_length = struct.unpack_from('>BIBIH', block, start)
            if cs >= 100 or packet_length < 10 or position+512+packet_length > offset: raise ValueError('Invalid directory entry')
            stream.seek(position+512); packet = stream.read(10)
            if len(packet) != 10 or packet[:2] != bytes.fromhex('8ad8'): raise ValueError('Invalid packet sync')
            if (packet[2], int.from_bytes(packet[3:5], 'big')) != (kind, packet_length): raise ValueError('Directory packet identity mismatch')
            if packet[5:10] != struct.pack('>IB', sec, cs): raise ValueError('Directory/header time mismatch')
            entries.append((kind, sec, cs, position+512, packet_length))
        if corrected:
            cursor=512
            for _,_,_,position,size in entries:
                if position!=cursor: raise ValueError('Directory entries disagree with contiguous stream')
                cursor+=size
            if cursor!=offset: raise ValueError('Incomplete contiguous packet stream')
    names = ('packet_type', 'seconds', 'centisecond', 'file_offset', 'packet_length')
    return {name: np.array([row[i] for row in entries], dtype=np.int64) for i, name in enumerate(names)}, dict(directory_pointer_adjustment=-int(corrected), directory_offset=offset, directory_length=length, stored_crc=int.from_bytes(block[-2:], 'big'), crc_verified=False, directory_header_identity_verified=True)


def select_housekeeping(directory, science_seconds):
    """Source l0_file query: (science integer seconds - 1, 0 ms); first HK >= it."""
    hk = np.flatnonzero(directory['packet_type'] == 4)
    clock = directory['seconds'][hk]*1000+directory['centisecond'][hk]*10
    order = np.argsort(clock, kind='stable'); hk, clock = hk[order], clock[order]
    query = (np.asarray(science_seconds, np.int64)-1)*1000
    position = np.searchsorted(clock, query, side='left'); valid = position < len(clock)
    result = np.full(query.shape, -1, dtype=np.int64); result[valid] = hk[position[valid]]
    return result, valid
