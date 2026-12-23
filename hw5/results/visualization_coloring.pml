load MMLigner_aligned.pdb, hw5_alignment
select rose, chain A
select alpha, chain B
color marine, rose
color red, alpha
show cartoon, hw5_alignment
orient hw5_alignment
save hw5_alignment_colored.pse
