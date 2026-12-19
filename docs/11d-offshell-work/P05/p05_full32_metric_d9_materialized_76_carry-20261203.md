# The 76-row folded minor materializes in the natural chart

Starting from the existing natural 72-row carry, materialize only the four new pivot columns: direct scalar 22000 copy 0, traceless 31111 full-quadric (left 0, raw right 1), two-form 31100 full-quadric (0,2), and the selected two-form 31110 full-quadric (1,0). The literal read ledger shares one right descent per column across disjoint exterior coordinates. It commits 136 new prefix cells and 16 additional pivot cells on rows 76 through 79. No existing prefix cell, source or top equation is replayed. The largest charged shared-right transaction is 7,941,850 moves; the cap is unchanged.

After projecting off the 72 old pivots, the literal block on rows 72 through 75, in that column order, is
[
egin{pmatrix}
0&21091&0&35671\
0&19477&56144&41089\
57847&46668&57014&26453\
0&30680&51186&1474
end{pmatrix}pmod{65521}.
]
The last column reads 4563 in the final direction. The independently reconstructed natural 76-minor is **57032**. The stored correction preserves every earlier row, changes the bottom vector by exactly the previously measured residual, and cancels in the top equations. This certifies one common exact fit through row 75 and supplies the natural carry for the separate 76–79 panel.

The materialization took 180.96 seconds and peak RSS 744,046,592 bytes. The sixteen already committed pivot cells on 76–79 are available to the new panel and do not on their own give a fit there.

[Arithmetic audit](p05_full32_metric_d9_materialized_76_carry-20261203.json) · [Literal carry and shared-right ledger](p05_full32_metric_d9_materialized_76_carry-20261203-ledger.json).
