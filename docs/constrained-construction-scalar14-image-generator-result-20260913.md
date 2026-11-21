# Scalar image generator established

All four modes pass: normal0.256s, memcheck0.614s, synccheck0.370s, replay0.295s. Seal `71db30337cadbae2b8eabab378de025dce2308b84f70cbd1dcbb67f8de22e658`.

The scalar image has exact DVR content3. Its generator is

    m(s)=s3 u13+s4 u11+s5 u9+s6 u7+s7 u5+s8 u3.

All six rational vectors u_k, covectors v_k and full spectral projectors are in the receipt and payload. Both endpoint profiles are nonzero, with six entries each. The36 projector products, eigenvalue/completeness equations, rank1 factor and all preimage equations pass exactly.

For Ftilde=Fhat/c, c=115075344384000, there is an especially simple constant integral preimage:

    b[6,7,10,11,12,13]=(288,-144,-48,8,48,-8).

Every other component is zero. N b=3b and v_l b=16 delta_(l,3), giving Ftilde(s)b=m(s) as a full polynomial identity. A preimage under the original Fhat is b/c. Constant c is a coefficient-field unit; no power of s has been divided out of the image.

This establishes the scalar image-lattice generator, not its outgoing radical or null-rotation action. The carrier is the FULL-U image over the localized null divisor, not the previously constrained source image or the pointwise null image.
