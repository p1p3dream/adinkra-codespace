# Native split-to-unit Fock convention

October 31, 2026. This note fixes the state convention used when a native split Morita source is evaluated with the archived unit-Fock curvature operator. It does not establish a physical selector or off-shell construction.

Let `A,R` be the two 8-bit split occupation masks and let `U_raw(A,R)` be the unit-Fock vector obtained from the rotor-transported formal creators, applying radical creators in descending bit order, then active creators in descending bit order, to the common vacuum `0xff00`. The formal annihilators kill this vacuum. The native split creator word yields the coordinate vector `|A,R>` with coefficient

`c(A,R)=(-1)^{|R|(|R|+1)/2}`.

Indeed, each descending active creator has no occupied lower active bit and contributes `+1`. At the `k`th descending radical creation, `prime_act` contributes `(-1)^k`, including its output-parity twist. Multiplying for `k=1,...,|R|` gives `c(A,R)`. A separate exact replay checked this formula on all 65,536 occupation states, covering 524,288 creator actions. Therefore the physical state map is

`U_phys(A,R)=c(A,R) U_raw(A,R)`.

The former `U_cd=(-1)^{|A||R|}U_phys` is an intertwiner for another graded tensor convention. It must not be used to join the native split M/N source with unit-Fock Fhat. Native radical generators act as `(-1)^|A| prime_act` and native active generators as `g_act`. The formal and unit generator systems obey the same Clifford anticommutation relations and are joined by the sealed Spin rotor. Since their creators generate every state from the same annihilator vacuum, the creator-word identity extends the generator intertwining to the entire 65,536-state module. The 2,048 sampled native-generator checks are regression tests of this algebraic argument, not its completeness premise.

The native charge routine also has an exact polynomial identity. Because `prime_active(b,A)=(-1)^{|A|+1}g_active(b,A)` on nonzero actions, its coded term `-c_a prime_active(15-a) prime_radical(a)` equals `c_a t_(15-a)r_a` with `c_a=radial_b(a,15-a)`. The sum is `q2_apply`. Under the rotor, the same bivector equals twice the archived unit charge, `2q_unit`, on every unit-Fock basis state. An independent implementation checked all 65,536 states and found zero off-diagonal entries. Consequently the M=q8 projector is frame-compatible under `U_phys`. The N_old polynomial uses the same ordered formal generators, with its coefficients and normalization bound by its separate archived B8 receipts.

The remaining physical-selector question is a quotient calculation: compute the image of the complete C_sigma-admissible three-factor correction module and compare it to the geometric right-Q target at the same filtered grade. A zero row for one source or one tensor convention is not sufficient.

Receipts:

- Native adapter: `actual-image-selector-split-to-unit-physical-adapter-audit.json`, SHA `54ee128c5434716677a03eabcf0015715a2a3bed0cf38564109d7ff0a7848063`.
- Global native creator word: `actual-image-selector-native-creator-word-global.json`, SHA `54d9ee0f9427147a2b4bda248aebaa5b7b4014de667740f903510efcb0b844bc`.
- Independent native adapter and q2 canaries: `actual-image-selector-split-to-unit-physical-adapter-independent-audit.json`, SHA `bea269f080f9c9159e042749e1b273b2f9f7812f3b3f49c7b11b3f4e2be2d6d0`.
- Global native q2 identity: `actual-image-selector-native-q2-unit-global-identity.json`, SHA `10c5c060562cb94ebf4d9970c45c9bf21d1dfd8091358f9e85048b1233366582`.
- Independent global q2 replay: `actual-image-selector-native-q2-global-independent-audit.json`, SHA `89e5bfdfaf0ea9e525308eae631da27031f78b48e1aaf693c589dc3de50a1a68`.
