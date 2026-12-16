"""Retrieval-owned restart streams for nominal-file processing."""
from dataclasses import dataclass, field
import numpy as np

@dataclass
class Stream:
    fraction: float = .35
    fits: int = 0
    restarted_fits: int = 0
    seed: int = -4221954
    iy: int = 0
    table: list = field(default_factory=lambda: [0]*32)
    count: int = 0

    def advance(self):
        self.seed = 16807*self.seed % 2147483647

    def draw(self):
        if self.iy == 0:
            self.seed = max(-self.seed, 1)
            for j in range(40, 0, -1):
                self.advance()
                if j <= 32:
                    self.table[j-1] = self.seed
            self.iy = self.table[0]
        self.advance()
        j = self.iy // 67108864
        self.iy, self.table[j] = self.table[j], self.seed
        self.count += 1
        F = np.float32
        return min(F(1)/F(2147483647)*F(self.iy), F(1)-F(1.2e-7))

    def reset(self, zero, fsr):
        F = np.float32
        return F(zero) + F(self.fraction)*F(fsr)*(F(2)*self.draw()-F(1))

class Retrieval:
    """One owner per nominal file. Each enabled filter has a separate stream."""
    order = (315, 225, 135, 45)
    def __init__(self, all_filters=False):
        filters = (3,4,5,6) if all_filters else (5,6)
        self.streams = {f: Stream(fraction=.15 if f in (3,4) else .35) for f in filters}

DEFAULT_POLICY = 'source_all_real4'
POLICIES = ('per_spectrum', 'source_atomic_real4', DEFAULT_POLICY)

def retrieval_state(policy):
    if policy not in POLICIES:
        raise ValueError(f'Unknown restart policy: {policy}')
    return None if policy == 'per_spectrum' else Retrieval(all_filters=policy == DEFAULT_POLICY)

def fit_options(state, brightness, packets, owners):
    if state is None:
        return dict(packet_indices=tuple(packets), initial_brightness=brightness)
    ordered = tuple(sorted(packets, key=lambda i: owners[i][3]))
    return dict(packet_indices=ordered, atomic_state=state, telescopes=state.order, initial_brightness=brightness)
