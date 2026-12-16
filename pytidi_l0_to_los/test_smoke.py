"""Small offline checks for the processing entry point and runtime resources."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent / '_engine'))
import unittest
import numpy as np
from daily import run
from daily.storage import code_identity
from retrieval.engineering import definition_fields
from geometry.magnetic import load_coefficients
from spectral_fit.state_v1 import retrieval_state

class RuntimeTest(unittest.TestCase):
    def test_resources(self):
        self.assertTrue(definition_fields())
        self.assertTrue(np.isfinite(load_coefficients()).all())
        self.assertIn('los_format/schema.json', code_identity())

    def test_scientific_defaults(self):
        self.assertEqual(run.DEFAULT_POLICY, 'source_all_real4')
        self.assertEqual(run.load_site.__module__, 'daily.run')
        from calibration.wind_fit import load_config
        self.assertEqual(load_config()['method'], 'source_ols')
        state = retrieval_state(run.DEFAULT_POLICY)
        first = state.streams[3].draw()
        state.streams[3].draw()
        for configuration in (4, 5, 6):
            self.assertEqual(state.streams[configuration].count, 0)
            self.assertEqual(state.streams[configuration].draw(), first)

if __name__ == '__main__':
    unittest.main()
