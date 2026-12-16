"""Reference-independent window ownership, source-background selection and support plan."""
import hashlib
import numpy as np


def packet_key_hash(values):return hashlib.sha256(np.asarray(sorted(values),dtype='>i8').tobytes()).hexdigest()
