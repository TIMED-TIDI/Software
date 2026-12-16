#!/usr/bin/env python3
"""Read the LOS-critical science and housekeeping records from TIDI TL0 files.

This is a conservative Level-0 reader.  It unpacks the confirmed 10-byte
record header, basic packet metadata, 255 raw gain/count pairs, and the type-4
temperature channels used by LOS. It does not apply background subtraction,
flat-fielding, radiometric calibration, spectral retrieval, or geolocation.

Validated against:
    TIDI_PB_2009001000203_2009001060034_O.TL0
"""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass
from pathlib import Path
from typing import BinaryIO, Iterator

import numpy as np

FILE_HEADER_SIZE = 512
RECORD_HEADER_SIZE = 10
SYNC_WORD = b"\x8a\xd8"
INDEX_MARKER = b"\x2b\xd4"

SCIENCE_RECORD_TYPE = 0
SCIENCE_RECORD_SIZE = 475
SCIENCE_DATA_SIZE = 465
N_SPECTRAL_CHANNELS = 255
ELEVATION_INTERCEPT_DEG = 30.3
ELEVATION_SLOPE_DEG_PER_COUNT = -0.004882813

HOUSEKEEPING_RECORD_TYPE = 4
HOUSEKEEPING_RECORD_SIZE = 302
HOUSEKEEPING_DATA_SIZE = 292
HOUSEKEEPING_PARAMETER_COUNT = 194
HOUSEKEEPING_EFFECTIVE_LAG_S = 58.0

THERMISTOR_INTERCEPT_C = -30.2
THERMISTOR_SPAN_C = 114.6
ADC_LEVELS = 4096.0
PREAMP_TEMP_COEFFICIENTS = np.asarray([-3.178425995396593e-8, 1.0445490556315597e-4, -0.13989429941799134, 44.01112685002796])
WINDOW_TEMP_COEFFICIENTS = np.asarray([-1.2272787743334755e-12, 1.470359938125868e-8, -6.253999085416421e-5, 0.0959629232080014, -80.56886984791193])
HOUSEKEEPING_TEMPERATURE_IDS = {
    "temp_fw_hsg": 13, "temp_etl_leaf": 18, "temp_etl_post": 19, "temp_etl_rod": 17,
    "temp_base": 14, "temp_pwr_sup": 15, "temp_processor": 20, "temp_1553": 16,
}
BARREL_TEMPERATURE_IDS = np.asarray([1, 4, 7, 10])
PEDESTAL_TEMPERATURE_IDS = np.asarray([3, 6, 9, 12])


class TL0FormatError(ValueError):
    """Raised when a TL0 file does not have the expected structure."""


@dataclass(frozen=True)
class TL0Record:
    """One framed record from the TL0 data-record region."""

    offset: int
    record_type: int
    length: int
    time_code: bytes
    data: bytes


class _BitReader:
    """Read unsigned fields from an MSB-first byte stream."""

    def __init__(self, data: bytes):
        self.data = data
        self.position = 0

    def read(self, width: int) -> int:
        if width < 0 or self.position + width > len(self.data) * 8:
            raise TL0FormatError("packed field extends beyond packet boundary")

        value = 0
        for _ in range(width):
            byte_index, bit_index = divmod(self.position, 8)
            bit = (self.data[byte_index] >> (7 - bit_index)) & 1
            value = (value << 1) | bit
            self.position += 1
        return value


def read_file_header(path: str | Path) -> bytes:
    """Return the uninterpreted 512-byte TL0 file header."""

    with Path(path).open("rb") as stream:
        header = stream.read(FILE_HEADER_SIZE)

    if len(header) != FILE_HEADER_SIZE:
        raise TL0FormatError("file is shorter than the 512-byte file header")

    return header


def _iter_records_from_stream(stream: BinaryIO) -> Iterator[TL0Record]:
    stream.seek(FILE_HEADER_SIZE)

    while True:
        offset = stream.tell()
        prefix = stream.read(5)

        if not prefix:
            return

        if len(prefix) != 5:
            raise TL0FormatError(f"truncated record header at byte {offset}")

        if prefix[:2] != SYNC_WORD:
            # The sample TL0 ends its data-record region with repeated
            # 0x2bd4 words followed by a record index.
            if prefix.startswith(INDEX_MARKER):
                return

            raise TL0FormatError(
                f"bad sync word at byte {offset}: {prefix[:2].hex()}"
            )

        record_type = prefix[2]
        length = int.from_bytes(prefix[3:5], byteorder="big")

        if length < RECORD_HEADER_SIZE:
            raise TL0FormatError(
                f"invalid record length {length} at byte {offset}"
            )

        remainder = stream.read(length - 5)

        if len(remainder) != length - 5:
            raise TL0FormatError(
                f"record at byte {offset} claims {length} bytes but is truncated"
            )

        yield TL0Record(
            offset=offset,
            record_type=record_type,
            length=length,
            time_code=remainder[:5],
            data=remainder[5:],
        )


def iter_records(path: str | Path) -> Iterator[TL0Record]:
    """Iterate over all framed records before the trailing TL0 index."""

    with Path(path).open("rb") as stream:
        yield from _iter_records_from_stream(stream)


def inventory(path: str | Path) -> Counter[tuple[int, int]]:
    """Count records by ``(record_type, total_record_length)``."""

    return Counter(
        (record.record_type, record.length)
        for record in iter_records(path)
    )


def _decode_science_state(value: int) -> dict[str, object]:
    """Decode the 24-bit science-state word using ScienceData0Packet.txt."""

    bits = _BitReader(value.to_bytes(3, byteorder="big"))

    result = {
        "lamp_status": bits.read(3),
        "spacecraft_warning": bool(bits.read(1)),
        "in_saa": bool(bits.read(1)),
        "filter_wheel_error": bool(bits.read(1)),
        "elevation_error": bool(bits.read(1)),
        "data_invalid": bool(bits.read(1)),
        "fw2_position_error": bool(bits.read(1)),
        "fw1_position_error": bool(bits.read(1)),
        "fw2_position_raw": bits.read(3),
        "fw1_position_raw": bits.read(3),
        "sun_avoidance": bool(bits.read(1)),
        "telescope_timing_error": bool(bits.read(1)),
        "filter_wheel_timing_error": bool(bits.read(1)),
        "shutter_timing_error": bool(bits.read(1)),
        "shutter4_open": bool(bits.read(1)),
        "shutter3_open": bool(bits.read(1)),
        "shutter2_open": bool(bits.read(1)),
        "shutter1_open": bool(bits.read(1)),
    }
    # load_tidi00.prc applies y = 1 + x to both three-bit wheel codes.
    result["fw2_position"] = result["fw2_position_raw"] + 1
    result["fw1_position"] = result["fw1_position_raw"] + 1
    return result


def _decode_science_data(data: bytes) -> dict[str, object]:
    if len(data) != SCIENCE_DATA_SIZE:
        raise TL0FormatError(
            f"science data has {len(data)} bytes; expected {SCIENCE_DATA_SIZE}"
        )

    # Operational load_tidi00.prc order: state, scan ID, exposure count,
    # four elevations, binning ID, integration time, then spectral bins.
    science_state_raw = int.from_bytes(data[:3], byteorder="big")
    result: dict[str, object] = {"science_state_raw": science_state_raw}
    result.update(_decode_science_state(science_state_raw))
    result["scan_table_id"] = int.from_bytes(data[3:5], byteorder="big")
    result["exposure_count"] = int.from_bytes(data[5:7], byteorder="big")

    elevation_bits = np.unpackbits(np.frombuffer(data[7:13], dtype=np.uint8)).reshape(4, 12)
    elevation_raw = elevation_bits.dot(1 << np.arange(11, -1, -1)).astype(np.uint16)

    result["telescope_elevation_raw"] = elevation_raw
    result["telescope_elevation_degrees"] = (
        ELEVATION_INTERCEPT_DEG
        + ELEVATION_SLOPE_DEG_PER_COUNT * elevation_raw.astype(np.float64)
    )

    result["binning_table_id"] = int.from_bytes(data[13:15], byteorder="big")
    result["integration_time_raw"] = int.from_bytes(data[15:17], byteorder="big")
    result["integration_time_s"] = result["integration_time_raw"] * 0.01

    spectral_bits = np.unpackbits(np.frombuffer(data[17:464], dtype=np.uint8))[:N_SPECTRAL_CHANNELS * 14]
    spectral_bits = spectral_bits.reshape(N_SPECTRAL_CHANNELS, 14)
    result["gain"] = spectral_bits[:, :2].dot(np.asarray([2, 1])).astype(np.uint8)
    result["counts"] = spectral_bits[:, 2:].dot(1 << np.arange(11, -1, -1)).astype(np.uint16)
    result["pad_bits"] = data[-2] & 0x3f
    result["checksum"] = data[-1]

    return result


def _thermistor_temperature(raw: np.ndarray | int) -> np.ndarray:
    return THERMISTOR_INTERCEPT_C + np.asarray(raw) * THERMISTOR_SPAN_C / ADC_LEVELS


def _decode_housekeeping_data(data: bytes) -> dict[str, object]:
    """Decode the LOS-relevant fields from a type-4 housekeeping packet."""

    if len(data) != HOUSEKEEPING_DATA_SIZE:
        raise TL0FormatError(f"housekeeping data has {len(data)} bytes; expected {HOUSEKEEPING_DATA_SIZE}")
    bits = np.unpackbits(np.frombuffer(data, dtype=np.uint8))
    raw = bits[:HOUSEKEEPING_PARAMETER_COUNT * 12].reshape(HOUSEKEEPING_PARAMETER_COUNT, 12).dot(1 << np.arange(11, -1, -1)).astype(np.uint16)
    result: dict[str, object] = {"raw_parameters": raw, "checksum": data[-1]}
    result["temp_ccd"] = -100.0 + raw[40] * 160.0 / ADC_LEVELS
    result["temp_preamp"] = np.polyval(PREAMP_TEMP_COEFFICIENTS, raw[26])
    result["temp_window"] = np.polyval(WINDOW_TEMP_COEFFICIENTS, raw[27])
    result.update({name: _thermistor_temperature(raw[parameter_id - 1]) for name, parameter_id in HOUSEKEEPING_TEMPERATURE_IDS.items()})
    result["temp_barrel"] = _thermistor_temperature(raw[BARREL_TEMPERATURE_IDS - 1])
    result["temp_pedestal"] = _thermistor_temperature(raw[PEDESTAL_TEMPERATURE_IDS - 1])
    return result


def iter_housekeeping(path: str | Path) -> Iterator[dict[str, object]]:
    """Yield decoded type-4 instrument housekeeping records.

    Parameters are packed as 194 unsigned 12-bit values followed by an 8-bit
    checksum. Parameter IDs and temperature conversions are validated for the
    LOS-relevant channels in the 2009-001 target file.
    """

    for record in iter_records(path):
        if record.record_type != HOUSEKEEPING_RECORD_TYPE or record.length != HOUSEKEEPING_RECORD_SIZE: continue
        packet = _decode_housekeeping_data(record.data)
        packet["file_offset"] = record.offset
        packet["mission_time_raw"] = int.from_bytes(record.time_code[:4], byteorder="big")
        packet["subsecond_raw"] = record.time_code[4]
        packet["gps_seconds"] = packet["mission_time_raw"]
        packet["centisecond"] = packet["subsecond_raw"]
        packet["effective_time"] = packet["gps_seconds"] + packet["centisecond"] / 100.0 - HOUSEKEEPING_EFFECTIVE_LAG_S
        yield packet


def read_housekeeping(path: str | Path) -> dict[str, np.ndarray]:
    """Load LOS-relevant type-4 housekeeping data into NumPy arrays."""

    packets = list(iter_housekeeping(path))
    if not packets: raise TL0FormatError("no 302-byte type-4 housekeeping records found")
    scalar_names = ("file_offset", "mission_time_raw", "subsecond_raw", "gps_seconds", "centisecond", "effective_time", "checksum", "temp_ccd", "temp_preamp", "temp_window", *HOUSEKEEPING_TEMPERATURE_IDS)
    output = {name: np.asarray([packet[name] for packet in packets]) for name in scalar_names}
    for name in ("raw_parameters", "temp_barrel", "temp_pedestal"): output[name] = np.stack([packet[name] for packet in packets])
    output["parameter_id"] = np.arange(1, HOUSEKEEPING_PARAMETER_COUNT + 1, dtype=np.int16)
    output["telescope"] = np.arange(1, 5, dtype=np.int8)
    return output


def iter_science(
    path: str | Path,
    *,
    max_packets: int | None = None,
    require_zero_padding: bool = True,
) -> Iterator[dict[str, object]]:
    """Yield decoded 475-byte packet-0 science records.

    The time code is GPS-epoch seconds plus an unsigned centisecond byte.
    """

    emitted = 0

    for record in iter_records(path):
        if record.record_type != SCIENCE_RECORD_TYPE:
            continue

        if record.length != SCIENCE_RECORD_SIZE:
            continue

        packet = _decode_science_data(record.data)

        if require_zero_padding and packet["pad_bits"] != 0:
            raise TL0FormatError(
                f"nonzero science padding at record byte {record.offset}"
            )

        packet["file_offset"] = record.offset
        packet["time_code_bytes"] = record.time_code
        packet["mission_time_raw"] = int.from_bytes(
            record.time_code[:4],
            byteorder="big",
        )
        packet["subsecond_raw"] = record.time_code[4]
        packet["gps_seconds"] = packet["mission_time_raw"]
        packet["centisecond"] = packet["subsecond_raw"]

        yield packet

        emitted += 1

        if max_packets is not None and emitted >= max_packets:
            return


def read_science(
    path: str | Path,
    *,
    max_packets: int | None = None,
    require_zero_padding: bool = True,
) -> dict[str, np.ndarray]:
    """Load basic metadata and raw spectra into NumPy arrays.

    Returns
    -------
    dict
        ``counts`` and ``gain`` have shape ``(packet, spectral_channel)``.
        Telescope elevation arrays have shape ``(packet, telescope)``.

    Notes
    -----
    Gain codes are raw two-bit values. Counts have not been gain-normalized
    or calibrated. GPS-to-UTC conversion requires the applicable leap-second
    offset and is intentionally not performed here.
    """

    packets = list(
        iter_science(
            path,
            max_packets=max_packets,
            require_zero_padding=require_zero_padding,
        )
    )

    if not packets:
        raise TL0FormatError("no 475-byte packet-0 science records found")

    scalar_names = (
        "file_offset",
        "mission_time_raw",
        "subsecond_raw",
        "gps_seconds",
        "centisecond",
        "scan_table_id",
        "exposure_count",
        "science_state_raw",
        "lamp_status",
        "spacecraft_warning",
        "in_saa",
        "filter_wheel_error",
        "elevation_error",
        "data_invalid",
        "fw2_position_error",
        "fw1_position_error",
        "fw2_position_raw",
        "fw1_position_raw",
        "fw2_position",
        "fw1_position",
        "sun_avoidance",
        "telescope_timing_error",
        "filter_wheel_timing_error",
        "shutter_timing_error",
        "shutter4_open",
        "shutter3_open",
        "shutter2_open",
        "shutter1_open",
        "binning_table_id",
        "integration_time_raw",
        "integration_time_s",
        "pad_bits",
        "checksum",
    )

    output = {
        name: np.asarray([packet[name] for packet in packets])
        for name in scalar_names
    }

    for name in (
        "telescope_elevation_raw",
        "telescope_elevation_degrees",
        "gain",
        "counts",
    ):
        output[name] = np.stack([packet[name] for packet in packets])

    output["time_code_bytes"] = np.stack(
        [
            np.frombuffer(packet["time_code_bytes"], dtype=np.uint8)
            for packet in packets
        ]
    )

    output["spectral_channel"] = np.arange(
        N_SPECTRAL_CHANNELS,
        dtype=np.int16,
    )

    # Retained as an alias so earlier plotting notebooks need only minimal
    # changes.  New code should prefer "spectral_channel".
    output["spectral_bin"] = output["spectral_channel"]
    output["telescope"] = np.asarray([4, 3, 2, 1], dtype=np.int8)

    # Compatibility for the existing scratchpad. Despite the old name, the
    # PRC conversion and operational LOS variable both use degrees.
    output["telescope_elevation_arcmin"] = output["telescope_elevation_degrees"]

    return output
