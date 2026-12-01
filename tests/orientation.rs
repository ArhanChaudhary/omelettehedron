//! Fixed orientation (`Limits::orientation`; see `omelettehedron::orientation`): both solvers'
//! solutions leave the puzzle solved as it was scrambled from, sticker for sticker, and are as
//! short as the exact distances found by meet in the middle on the sticker model, which knows
//! nothing of the internal frame. The small tiers, built in memory once.

use omelettehedron::coord::{move_tables, N_CORNER};
use omelettehedron::cube::*;
use omelettehedron::geometry::{face_of_normal, mat_vec, transpose, FACES};
use omelettehedron::notation::*;
use omelettehedron::optimal::search::{self as opt, Stop};
use omelettehedron::optimal::tables::{OptTables, OptTier};
use omelettehedron::orientation::{rotations, N_ROT};
use omelettehedron::pattern;
use omelettehedron::search::{self as tp, Report};
use omelettehedron::tables::{AeSym, Tables, N_P2_EDGE};
use rand::{Rng, SeedableRng};
use std::collections::hash_map::Entry;
use std::collections::HashMap;
use std::sync::OnceLock;

fn two_phase() -> &'static Tables<AeSym> {
    static T: OnceLock<Tables<AeSym>> = OnceLock::new();
    T.get_or_init(|| Tables::generate(AeSym::new(false), MoveSet::FACE, false))
}

fn optimal() -> &'static OptTables {
    static T: OnceLock<OptTables> = OnceLock::new();
    T.get_or_init(|| OptTables::generate(OptTier::Small, MoveSet::FACE, false).unwrap())
}

fn pool(threads: usize) -> rayon::ThreadPool {
    rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .unwrap()
}

/// Ending as scrambled from.
fn fixed() -> Option<Frame> {
    Some(Frame::identity())
}

fn solve_opt(c: Cube, fr: Frame, orientation: Option<Frame>, threads: usize) -> opt::Outcome {
    let b = optimal().small().unwrap();
    let limits = opt::Limits {
        orientation,
        ..opt::Limits::default()
    };
    pool(threads).install(|| opt::solve(&b, c, fr, &limits, false))
}

fn solve_tp(c: Cube, fr: Frame, orientation: Option<Frame>, threads: usize) -> tp::Outcome {
    let limits = tp::Limits {
        orientation,
        ..tp::Limits::default()
    };
    pool(threads).install(|| tp::solve(two_phase(), c, fr, &limits, Report::Quiet))
}

/// The 16 face turns as sticker permutations.
fn turns() -> &'static Vec<Vec<usize>> {
    static T: OnceLock<Vec<Vec<usize>>> = OnceLock::new();
    T.get_or_init(|| {
        (0..8)
            .flat_map(|f| [true, false].map(|cw| defs().sm.face_turn(f, cw)))
            .collect()
    })
}

const RADIUS: usize = 4;

/// The sticker states within `RADIUS` face turns of `st`, with their distances.
fn ball(st: &Stickers) -> HashMap<Stickers, usize> {
    let mut dist = HashMap::from([(*st, 0)]);
    let mut front = vec![*st];
    for d in 1..=RADIUS {
        let mut next = vec![];
        for x in &front {
            for p in turns() {
                let y = permute_stickers(x, p);
                if let Entry::Vacant(e) = dist.entry(y) {
                    e.insert(d);
                    next.push(y);
                }
            }
        }
        front = next;
    }
    dist
}

/// The fewest face turns that turn sticker state `st` into the solved puzzle as scrambled from
/// (not turned), if at most `2 * RADIUS`: meet in the middle, `st u = solved w` for turns `u`
/// and `w` of at most `RADIUS` each.
fn exact(st: &Stickers) -> Option<usize> {
    static SOLVED: OnceLock<HashMap<Stickers, usize>> = OnceLock::new();
    let solved = SOLVED.get_or_init(|| ball(&solved_stickers(defs())));
    ball(st)
        .iter()
        .filter_map(|(y, &k)| solved.get(y).map(|&d| k + d))
        .min()
}

/// Up to `max_turns` random face turns; with `rotations`, then up to two whole-puzzle
/// rotations, so that the puzzle is held another way than it was scrambled from (a rotation
/// alone takes 16 face turns to undo).
fn random_position(rng: &mut impl Rng, max_turns: usize, rotations: bool) -> Vec<PhysMove> {
    let mut sc: Vec<PhysMove> = (0..rng.gen_range(0..=max_turns))
        .map(|_| PhysMove::face(rng.gen_range(0..8), rng.gen()))
        .collect();
    if rotations {
        for _ in 0..rng.gen_range(1..=2) {
            let f = rng.gen_range(0..8);
            let text = format!(
                "{}v{}",
                omelettehedron::geometry::FACE_NAMES[f],
                if rng.gen() { "" } else { "'" }
            );
            sc.extend(parse_moves(&text).unwrap());
        }
    }
    sc
}

/// `solution` turns the puzzle after `scramble` back into the solved puzzle as scrambled from.
fn check_fixed(scramble: &[PhysMove], solution: &[PhysMove]) {
    let solved = solved_stickers(defs());
    let st = apply_physical(&apply_physical(&solved, scramble), solution);
    assert_eq!(
        st,
        solved,
        "not solved as scrambled from: {} / {}",
        format_moves(scramble),
        format_moves(solution)
    );
}

/// The rotation of each phase-2 position's completions, against breadth-first search over
/// (position, rotation still to make) from (solved, none) with every A-move: each position is
/// reached with exactly its table rotation (so all its completions make it), at its phase-2
/// distance; completions found from it are as long as the table says, solve, and make it.
#[test]
fn phase2_rotations() {
    let p2 = &two_phase().p2;
    let rt = rotations();
    let rot = p2.rot_table();
    let mt = move_tables();
    let a_moves: Vec<usize> = (0..N_MOVES).filter(|&m| is_a_move(m)).collect();
    let n = N_CORNER * N_P2_EDGE;
    assert_eq!(rot.len(), n);
    let mut dist = vec![u8::MAX; n * N_ROT];
    dist[0] = 0;
    let mut front = vec![0usize];
    let mut d = 0;
    while !front.is_empty() {
        let mut next = vec![];
        for &x in &front {
            let (i, q) = (x / N_ROT, x % N_ROT);
            let (c, e) = (i / N_P2_EDGE, i % N_P2_EDGE);
            for &m in &a_moves {
                // from i m, the move m^-1 leads to i: there rotation m^-1 q is left to make
                let j = mt.c[c][m] as usize * N_P2_EDGE + p2.emoves[e][m] as usize;
                let r = usize::from(rt.of_move[inverse_move(m)]);
                let y = N_ROT * j + usize::from(rt.mul[r][q]);
                if dist[y] == u8::MAX {
                    dist[y] = d + 1;
                    next.push(y);
                }
            }
        }
        front = next;
        d += 1;
    }
    let mut per_rotation = [0usize; N_ROT];
    for i in 0..n {
        let reached: Vec<usize> = (0..N_ROT)
            .filter(|&q| dist[N_ROT * i + q] != u8::MAX)
            .collect();
        assert_eq!(reached, [usize::from(rot[i])], "index {i}");
        assert_eq!(dist[N_ROT * i + reached[0]], p2.dist[i], "index {i}");
        per_rotation[reached[0]] += 1;
    }
    assert_eq!(per_rotation, [n / N_ROT; N_ROT]);
    let mut rng = rand_xoshiro::Xoshiro256PlusPlus::seed_from_u64(31);
    for _ in 0..300 {
        let w: Vec<usize> = (0..rng.gen_range(0..25))
            .map(|_| a_moves[rng.gen_range(0..a_moves.len())])
            .collect();
        let x = Cube::solved().apply_seq(&w);
        // the inverse of w is a completion, with its rotation
        let back: Vec<usize> = w.iter().rev().map(|&m| inverse_move(m)).collect();
        let q = rt.of_path(back.iter().copied());
        assert_eq!(p2.rotation(&x), Some(q));
        let d = p2.length_rot(&x, q).unwrap();
        assert!(usize::from(d) <= w.len());
        for other in (0..N_ROT as u8).filter(|&o| o != q) {
            assert_eq!(p2.length_rot(&x, other), None);
            assert_eq!(p2.solve_rot(&x, other), None);
        }
        let s = p2.solve_rot(&x, q).unwrap();
        assert_eq!(s.len(), usize::from(d));
        assert_eq!(x.apply_seq(&s), Cube::solved());
        assert_eq!(rt.of_path(s.iter().copied()), q);
    }
}

/// The optimal solver's fixed-orientation solutions: exact on the sticker model, of the exact
/// length, never shorter than without a fixed orientation, and at most the scramble's length.
#[test]
fn optimal_solver_matches_exact_distances() {
    let mut rng = rand_xoshiro::Xoshiro256PlusPlus::seed_from_u64(32);
    let solved = solved_stickers(defs());
    for k in 0..60 {
        let sc = random_position(&mut rng, 2 * RADIUS, false);
        let (c, fr) = scramble_to_cube(&sc);
        let st = apply_physical(&solved, &sc);
        let o = solve_opt(c, fr, fixed(), if k % 2 == 0 { 1 } else { 8 });
        assert_eq!(o.stop, Stop::Solved, "{}", format_moves(&sc));
        let len = o.length.unwrap();
        for sol in &o.solutions {
            check_fixed(&sc, sol);
        }
        match exact(&st) {
            Some(e) => assert_eq!(len, e, "{}", format_moves(&sc)),
            None => assert!(len > 2 * RADIUS, "{}", format_moves(&sc)),
        }
        assert!(len <= sc.len());
        let free = solve_opt(c, fr, None, 8).length.unwrap();
        assert!(free <= len);
    }
}

/// An optimal sequence of face turns that turns the whole puzzle like `Uv` (16 moves, proven by
/// the optimal solver with the medium tier). Followed by its first `k` moves, `Uv` is exactly
/// `16 - k` moves from the puzzle as scrambled from (a shorter way would make a shorter
/// sequence here), though in any orientation it may be closer.
const UV: &str = "D U' B' BR D U' L' BL D U' R' F D U' B' BR";

/// `Uv` followed by the first `k` moves of [`UV`].
fn near_uv(k: usize) -> Vec<PhysMove> {
    let mut sc = parse_moves("Uv").unwrap();
    sc.extend(&parse_moves(UV).unwrap()[..k]);
    sc
}

/// Positions near a whole-puzzle rotation, where the orientation is what costs the moves.
#[test]
fn near_a_rotation() {
    check_fixed(&parse_moves("Uv").unwrap(), &parse_moves(UV).unwrap());
    for k in 8..=16 {
        let sc = near_uv(k);
        let (c, fr) = scramble_to_cube(&sc);
        let o = solve_opt(c, fr, fixed(), 8);
        assert_eq!(o.length, Some(16 - k), "k = {k}");
        check_fixed(&sc, &o.solutions[0]);
        let t = solve_tp(c, fr, fixed(), if k % 2 == 0 { 1 } else { 8 });
        assert!(t.optimal);
        assert_eq!(t.length, Some(16 - k), "k = {k}");
        check_fixed(&sc, t.solution.as_ref().unwrap());
        assert!(solve_opt(c, fr, None, 8).length.unwrap() <= 16 - k);
    }
    // in any orientation, Uv alone is solved
    let (c, fr) = scramble_to_cube(&near_uv(0));
    assert_eq!(c, Cube::solved());
    assert_eq!(solve_opt(c, fr, None, 1).length, Some(0));
}

/// The two-phase solver proves the same fixed-orientation lengths as the optimal solver, on
/// short positions and on 11-move scrambles, with exact solutions.
#[test]
fn two_phase_matches_optimal_solver() {
    let mut rng = rand_xoshiro::Xoshiro256PlusPlus::seed_from_u64(33);
    for k in 0..40 {
        let sc = random_position(&mut rng, if k < 25 { 2 * RADIUS } else { 11 }, false);
        let (c, fr) = scramble_to_cube(&sc);
        let threads = if k % 2 == 0 { 1 } else { 8 };
        let a = solve_tp(c, fr, fixed(), threads);
        let b = solve_opt(c, fr, fixed(), 8);
        assert!(a.optimal, "{}", format_moves(&sc));
        assert_eq!(a.length, b.length, "{}", format_moves(&sc));
        check_fixed(&sc, a.solution.as_ref().unwrap());
    }
}

/// Without a proof (stopping at the first solution of at most 40 moves) the two-phase
/// solutions are exact too, also on positions held turned.
#[test]
fn first_solutions_are_exact() {
    let mut rng = rand_xoshiro::Xoshiro256PlusPlus::seed_from_u64(34);
    let limits = tp::Limits {
        max_length: Some(40),
        orientation: fixed(),
        ..tp::Limits::default()
    };
    for k in 0..2 {
        let sc = random_position(&mut rng, 25, k % 2 == 0);
        let (c, fr) = scramble_to_cube(&sc);
        let o = pool(8).install(|| tp::solve(two_phase(), c, fr, &limits, Report::Quiet));
        check_fixed(&sc, o.solution.as_ref().unwrap());
    }
    // solved as scrambled from: nothing to do
    let (c, fr) = scramble_to_cube(&parse_moves("U U U").unwrap());
    assert_eq!(solve_tp(c, fr, fixed(), 1).length, Some(0));
    assert_eq!(solve_opt(c, fr, fixed(), 1).length, Some(0));
}

/// Patterns: a fixed-orientation solution ends in the hold asked for (the standard hold of the
/// default letters, or the same hold in other letters), whichever way the pattern was held;
/// a hold that turning cannot reach has no frame.
#[test]
fn patterns_end_in_the_hold() {
    let mut rng = rand_xoshiro::Xoshiro256PlusPlus::seed_from_u64(35);
    let hold = pattern::default_hold();
    assert_eq!(hold.iter().collect::<String>(), "WRGPBOYA");
    let letters = ['k', 'l', 'm', 'n', 'o', 'p', 'q', 'r'];
    let rename = |c: char| {
        letters[pattern::DEFAULT_SYMBOLS
            .iter()
            .position(|&x| x == c)
            .unwrap()]
    };
    for k in 0..12 {
        // (held turned: near Uv, a known distance away)
        let sc = if k % 3 == 2 {
            near_uv(8 + k / 3)
        } else {
            random_position(&mut rng, 9, false)
        };
        let p = pattern::of_moves(&sc);
        let q: [char; pattern::STICKERS] = p.map(rename);
        for (p, hold) in [(p, hold), (q, hold.map(rename))] {
            let c = pattern::position(&p).unwrap();
            let f = Frame(pattern::hold_frame(&p, &hold).unwrap());
            let o = solve_opt(c, Frame::identity(), Some(f), 8);
            assert_eq!(pattern::after(&p, &o.solutions[0]), pattern::solved(&hold));
            let t = solve_tp(c, Frame::identity(), Some(f), 8);
            assert_eq!(t.length, o.length);
            let sol = t.solution.unwrap();
            assert_eq!(pattern::after(&p, &sol), pattern::solved(&hold));
            if k % 3 == 2 {
                assert_eq!(sol.len(), 16 - (8 + k / 3));
            }
        }
        // the standard hold turned a quarter about the front corner (the halves swapped), and
        // the standard colours mirrored (R with L, BR with BL): no face turns reach them
        let quarter: [char; 8] = pattern::PICTURE_FACES.map(|f| {
            let g = face_of_normal(mat_vec(&transpose(&SWAP_AB), FACES[f]));
            pattern::DEFAULT_SYMBOLS[g]
        });
        let mut mirrored = hold;
        mirrored.swap(1, 3);
        mirrored.swap(5, 7);
        for h in [quarter, mirrored] {
            assert_eq!(pattern::hold_frame(&p, &h), None, "{h:?}");
        }
    }
}
