# A smooth convex cone with semidefinite second fundamental form whose billiard has infinitely many reflections

[Paper (PDF)](smooth-cone-billiard-infinitely-many-reflections.pdf)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25158485.svg)](https://doi.org/10.5281/zenodo.25158485)

Yitzchak Shmalo (Einstein Institute of Mathematics and the Rachel and Selim Benin School of Computer Science and
Engineering, The Hebrew University of Jerusalem)

Archived on Zenodo: https://doi.org/10.5281/zenodo.25158485

## Abstract

Mironov and Yin proved that every billiard trajectory inside a cone over a strictly convex closed $C^3$ hypersurface
with positive definite second fundamental form has finitely many reflections, and Bialy and Mironov asked whether
positive semidefiniteness is enough. It is not. In every dimension $n\ge3$ we construct a bounded strictly convex
domain $D$ in the hyperplane $\{x_n=1\}$ with $C^\infty$ boundary and positive semidefinite second fundamental form
such that the cone over $D$ has a billiard trajectory with infinitely many transverse reflections. The reflection times
tend to infinity and the trajectory stays at distance at least one from the vertex. The same cone also has a trajectory
whose reflections accumulate in finite time. The curvature of the section vanishes to infinite order at the point where
the reflections accumulate.

## Files

- `smooth-cone-billiard-infinitely-many-reflections.tex`, `.pdf`: the paper.
- `check_orbit.py`: follows the trajectory through its first nineteen reflections with 180-digit decimal arithmetic
  (Python 3, standard library only).
- `CHECK.log`: its output.

## Reference

M. Bialy and A. E. Mironov, *Integrable billiards and related topics*, Proceedings of the International Congress of
Mathematicians 2026, Vol. 5, 42-58; arXiv:2510.03790, Section 9.7(3).
