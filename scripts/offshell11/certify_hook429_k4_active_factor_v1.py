#!/usr/bin/env python3
"""Physical-frame degree-four hook429 active factor maps."""

import certify_hook429_k2_active_factor_v1 as base


if __name__ == '__main__':
    base.SOURCE = base.BASE / 'hook429_k4_even_highest_v1.json'
    base.OUT = base.BASE / 'hook429_k4_active_factor_v1.json'
    base.DEGREE = 4
    base.main()
