# Symbolic-module backend inventory

Date: 2026-10-28. This is a local availability check, not a production backend decision.

- Singular 4.4.1 is installed at `/opt/homebrew/bin/Singular`. No installation was performed.
- `sage`, `M2`, `magma`, and `wolframscript` were not found on the local path. Python `sympy` was not importable in the current interpreter. This does not rule out tools on another host or environment.
- A two-variable fixture over Q was run in Singular with graded degree ordering:

  ```text
  ring r = 0,(x,y),dp;
  ideal i = x2-y2, x*y;
  poly f = x3;
  print(reduce(f,std(i)));       // 0
  print(lift(i,ideal(f)));       // x, y
  ```

- The exported identity `x^3 = x(x^2-y^2) + y(xy)` is checked independently by the Rust typed-map fixture `independent_toy_polynomial_lift_certificate` in `src/offshell11/presentation.rs`.

The fixture demonstrates that a small membership witness can be exported and verified without Singular. It does not demonstrate complete syzygy export, critical-pair certificates, term-order interoperability for the 11-variable case, or resource feasibility for the 11D modules. Singular remains a discovery candidate only. No production algebra backend has been selected.
