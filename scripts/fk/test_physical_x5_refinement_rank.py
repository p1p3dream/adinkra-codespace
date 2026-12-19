#!/usr/bin/env python3
"""Small exact controls for the stacked seven-band projected rank."""

import unittest
from unittest.mock import patch

import numpy as np

import audit_physical_x5_gauge_channels as audit


class RefinementRank(unittest.TestCase):
    def test_duplicate_profile_rows_do_not_double_count(self):
        p = audit.REFINEMENT_PRIMES[0]
        lead = np.zeros((75,77,2),dtype=np.int64)
        lead[np.arange(75), np.arange(75), 0] = 1
        cubic = np.zeros((1,77,2),dtype=np.int64)
        base = {
            "gauge_source_degrees":[2,5], "vector_zero_momenta":None,
            "joint_rank_lower_bound":75, "dressed_and_quartic_needed_columns":[75,76],
        }
        order = [(profile,band) for profile,bands in audit.REFINEMENT_PROFILES.items() for band in bands]
        data = {k:{j:np.zeros((3,1,2),dtype=np.uint32) for j in [75,76]} for k in order}
        for k in order:
            data[k][75][:,0,0] = 3  # All seven bands initially give the same residual.
        with patch.object(audit,"restricted_rows",side_effect=lambda kind,*_: np.arange(75 if kind=="leading" else 1)),              patch.object(audit,"chosen_rows",return_value=np.arange(1)),              patch.object(audit,"REFINEMENT_BANDS",{b:(1,1) for _,b in order}):
            r=base.copy()
            audit.refinement_case(r,lead,cubic,p,list(range(77)),data)
            self.assertEqual(r["refinement_rank_increment"],1)
            self.assertEqual(r["complete_modular_kernel_after_refinement"],[[[76,1,0]]])
            data["lowest-transverse-Koszul","cubic"][76][:,0,1]=5
            r=base.copy()
            audit.refinement_case(r,lead,cubic,p,list(range(77)),data)
            self.assertEqual(r["joint_rank_with_fused_lowest_refinement_lower_bound"],77)
            self.assertEqual(r["complete_modular_kernel_after_refinement"],[])
            # Take away the independent 76-coordinate response on one
            # band. It is now absent data, not a certified zero column.
            del data["lowest-transverse-Koszul","quartic"][76]
            r=base.copy()
            audit.refinement_case(r,lead,cubic,p,list(range(77)),data)
            self.assertEqual(r["joint_rank_with_fused_lowest_refinement_lower_bound"],76)
            self.assertIsNone(r["complete_modular_kernel_after_refinement"])


if __name__=="__main__":
    unittest.main()
