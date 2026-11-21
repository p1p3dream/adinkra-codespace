#!/usr/bin/env python3
"""Physical-frame degree-seven hook429 active factor maps."""

import certify_hook429_k3_active_factor_v1 as base


if __name__ == '__main__':
    base.SOURCE = base.BASE / 'hook429_k7_odd_highest_v1.json'
    base.OUT = base.BASE / 'hook429_k7_active_factor_v1.json'
    base.DEGREE = 7
    base.main()
