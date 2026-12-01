//! Fixed orientation: solutions that leave the puzzle solved in one given orientation (by
//! default the one it was scrambled from: white U, red R, green F, purple L, ...) rather than in
//! any of the 12 that face turns can reach.
//!
//! The internal frame holds the front corner still, so an internal wide turn (a front-face
//! turn) also turns the frame ([`Frame::to_physical`]): a solution from frame `F` ends in frame
//! `F R`, where `R` is the product of its moves' rotations ([`Rotations::of_path`]), and it ends
//! in the target frame `T` exactly when `R = F^-1 T` ([`Rotations::required`]). The pruning
//! tables bound the distance to solved in any orientation, which is a lower bound here too, so
//! the solvers search as before and check `R` where a solution is completed: the optimal solver
//! when a path reaches solved, the two-phase solver in phase 2, whose table then also holds the
//! rotation still to make ([`crate::tables::Phase2::length_rot`]).
//!
//! What it costs: turning the whole puzzle takes 16 face turns (`Uv`: proven with the optimal
//! solver), so near a rotation the orientation is most of the solution. A-moves never turn the
//! whole puzzle alone, so each phase-2 position has exactly one rotation its completions make,
//! and only about 1 in 12 phase-1 leaves can be completed: the two-phase solver's first
//! solutions come later (5-10x on random positions), and on positions near a rotation, whose
//! phase-1 bounds are near 0, it barely gets anywhere (`Uv`: nothing within 120 s on the
//! medium tier); the optimal solver has no such weakness.
//!
//! Face turns only. With slices or wide turns the canonical move order
//! ([`crate::cube::allowed_after`]) is no longer complete once the rotation counts: `X Xw'` is a
//! slice only up to a rotation about its axis, and an internal move then stands for two
//! physical moves that differ by such a rotation (a front-face turn or a back-face wide turn).

use crate::cube::{move_cw, slot, slot_face, slot_is_wide, MoveSet, MAX_MOVES, SWAP_AB};
use crate::geometry::{face_rotation, mat_mul, opposite, rotation_group, transpose, Mat};
use crate::notation::Frame;
use std::sync::OnceLock;

/// Number of whole-puzzle rotations that face turns can make.
pub const N_ROT: usize = 12;

/// The rotations that face turns can make, as indices `0..N_ROT` (0 is the identity), with
/// their products and the rotation of each internal move.
pub struct Rotations {
    /// [`rotation_group`], identity first
    pub mats: Vec<Mat>,
    /// `mul[a][b]`: the index of `mats[a] * mats[b]`
    pub mul: [[u8; N_ROT]; N_ROT],
    /// the index of each inverse
    pub inv: [u8; N_ROT],
    /// the rotation by which each internal move turns the frame: that of its front face for a
    /// wide turn, the identity for single and slice turns
    pub of_move: [u8; MAX_MOVES],
    /// `swap[r]`: the index of `SWAP_AB * mats[r] * SWAP_AB^-1`, the same rotation in the frame
    /// of the position conjugated by `SWAP_AB`
    pub swap: [u8; N_ROT],
}

/// The rotations, built once.
pub fn rotations() -> &'static Rotations {
    static R: OnceLock<Rotations> = OnceLock::new();
    R.get_or_init(build)
}

fn build() -> Rotations {
    let mats = rotation_group();
    // (the 12 matrices form a group, so products, inverses and conjugates are found; 0 is
    // never used)
    let find = |m: &Mat| mats.iter().position(|x| x == m).unwrap_or(0) as u8;
    let mul = std::array::from_fn(|a| std::array::from_fn(|b| find(&mat_mul(&mats[a], &mats[b]))));
    let inv = std::array::from_fn(|a| find(&transpose(&mats[a])));
    let of_move = std::array::from_fn(|m| {
        let s = slot(m);
        if slot_is_wide(s) {
            find(&face_rotation(opposite(slot_face(s)), move_cw(m)))
        } else {
            0
        }
    });
    let swap =
        std::array::from_fn(|r| find(&mat_mul(&mat_mul(&SWAP_AB, &mats[r]), &transpose(&SWAP_AB))));
    Rotations {
        mats,
        mul,
        inv,
        of_move,
        swap,
    }
}

impl Rotations {
    /// The index of rotation `m`, if face turns can make it.
    pub fn index(&self, m: &Mat) -> Option<u8> {
        self.mats.iter().position(|x| x == m).map(|i| i as u8)
    }

    /// The rotation of a sequence of internal moves: the product of its moves' rotations, the
    /// first move's leftmost.
    pub fn of_path(&self, moves: impl IntoIterator<Item = usize>) -> u8 {
        moves.into_iter().fold(0, |r, m| {
            self.mul[usize::from(r)][usize::from(self.of_move[m % MAX_MOVES])]
        })
    }

    /// The rotation that a solution from `frame` must make to end in frame `target`
    /// (`frame^-1 * target`), or `None` if face turns cannot make it.
    pub fn required(&self, frame: Frame, target: Frame) -> Option<u8> {
        self.index(&mat_mul(&transpose(&frame.0), &target.0))
    }

    /// The rotation of a fixed-orientation solve ([`Rotations::required`]), or `None` if the
    /// search cannot give it: only face turns are supported (see the module docs).
    pub fn for_solve(&self, moves: MoveSet, frame: Frame, target: Frame) -> Option<u8> {
        if moves == MoveSet::FACE {
            self.required(frame, target)
        } else {
            None
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cube::{defs, inverse_move, solved_stickers, Cube, N_MOVES};
    use crate::geometry::IDENTITY;
    use crate::notation::{apply_physical, scramble_to_cube, solution_to_physical, PhysMove};
    use rand::{Rng, SeedableRng};

    #[test]
    fn tables_are_a_group() {
        let r = rotations();
        assert_eq!(r.mats.len(), N_ROT);
        assert_eq!(r.mats[0], IDENTITY);
        for a in 0..N_ROT {
            assert_eq!(r.mul[a][usize::from(r.inv[a])], 0);
            assert_eq!(r.mats[usize::from(r.swap[a])], {
                let m = mat_mul(&SWAP_AB, &r.mats[a]);
                mat_mul(&m, &transpose(&SWAP_AB))
            });
            for b in 0..N_ROT {
                assert_eq!(
                    r.mats[usize::from(r.mul[a][b])],
                    mat_mul(&r.mats[a], &r.mats[b])
                );
            }
        }
        // a move and its inverse turn the frame back
        for m in 0..MAX_MOVES {
            let (a, b) = (r.of_move[m], r.of_move[inverse_move(m)]);
            assert_eq!(r.mul[usize::from(a)][usize::from(b)], 0);
        }
    }

    /// The frame after a sequence of internal moves, printed as physical moves the usual way,
    /// is the start frame times the rotation of the sequence.
    #[test]
    fn rotation_of_path_is_the_frame_change() {
        let r = rotations();
        let mut rng = rand_xoshiro::Xoshiro256PlusPlus::seed_from_u64(11);
        for _ in 0..200 {
            let start = Frame(r.mats[rng.gen_range(0..N_ROT)]);
            let path: Vec<usize> = (0..rng.gen_range(0..30))
                .map(|_| rng.gen_range(0..MAX_MOVES))
                .collect();
            let end = path.iter().fold(start, |f, &m| f.to_physical(m, false).1);
            let rot = r.mats[usize::from(r.of_path(path.iter().copied()))];
            assert_eq!(end.0, mat_mul(&start.0, &rot));
            assert_eq!(r.required(start, end), Some(r.of_path(path)));
        }
    }

    /// The inverse of a face-turn scramble makes the required rotation, and its physical moves
    /// give the solved puzzle sticker for sticker (in the orientation it was scrambled from).
    #[test]
    fn inverse_scramble_has_the_required_rotation() {
        let r = rotations();
        let solved = solved_stickers(defs());
        let mut rng = rand_xoshiro::Xoshiro256PlusPlus::seed_from_u64(12);
        for _ in 0..100 {
            let sc: Vec<PhysMove> = (0..rng.gen_range(0..30))
                .map(|_| PhysMove::face(rng.gen_range(0..8), rng.gen()))
                .collect();
            let (c, fr) = scramble_to_cube(&sc);
            let mut f = Frame::identity();
            let mut internal = vec![];
            for &pm in &sc {
                let (m, nf) = f.to_internal(pm);
                internal.push(m);
                f = nf;
            }
            let inv: Vec<usize> = internal.iter().rev().map(|&m| inverse_move(m)).collect();
            assert!(inv.iter().all(|&m| m < N_MOVES));
            assert_eq!(c.apply_seq(&inv), Cube::solved());
            assert_eq!(
                r.for_solve(MoveSet::FACE, fr, Frame::identity()),
                Some(r.of_path(inv.iter().copied()))
            );
            let phys = solution_to_physical(fr, &inv, false);
            let st = apply_physical(&apply_physical(&solved, &sc), &phys);
            assert_eq!(st, solved);
        }
        // slices and wide turns are not supported
        let slice = MoveSet {
            slice: true,
            ..MoveSet::FACE
        };
        let wide = MoveSet {
            wide: true,
            ..MoveSet::FACE
        };
        for moves in [slice, wide] {
            assert_eq!(
                r.for_solve(moves, Frame::identity(), Frame::identity()),
                None
            );
        }
    }
}
