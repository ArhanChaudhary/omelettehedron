//! `omelettehedron interactive two-phase | optimal | combined`: load a solver's tables once,
//! then solve positions given as commands, one per line on stdin. A solve runs in the
//! background while the next command is read, so that it can be stopped or asked about; a new
//! solve stops the running one first.
//!
//! Results go to stdout, as `solve` prints them; table messages, errors and, on a terminal, the
//! `> ` prompt go to stderr. Every line goes through one [`Console`], which redraws the prompt
//! below the lines a solve prints while the prompt is shown.

use super::args::{LimitArgs, TableArgs, UsualArgs};
use super::input::{parse_usual, read_position, Job};
use super::load::{
    optimal_tables, optimal_tier, pool, two_phase_tier, with_bounds, with_two_phase,
};
use super::report::{Detail, Sink, Text, Tracker};
use super::solve::{self, Both, CombinedSetup};
use super::Error;
use clap::Parser;
use omelettehedron::bench::random_positions;
use omelettehedron::combined::{self, Found, Source};
use omelettehedron::cube::MoveSet;
use omelettehedron::notation::Frame;
use omelettehedron::optimal::search as opt;
use omelettehedron::optimal::tables::OptTier;
use omelettehedron::pattern;
use omelettehedron::search as tp;
use omelettehedron::tables::{table_dir, Tier};
use std::fmt::Write as _;
use std::io::{BufRead, IsTerminal, Write};
use std::sync::{Arc, Mutex, PoisonError};
use std::thread::{Scope, ScopedJoinHandle};
use std::time::{Duration, Instant};

/// The solver of a session.
#[derive(clap::Subcommand)]
pub enum Method {
    /// The two-phase solver (as `solve two-phase`)
    #[command(after_help = COMMANDS)]
    TwoPhase(TwoPhaseArgs),
    /// The optimal solver (as `solve optimal`)
    #[command(after_help = COMMANDS)]
    Optimal(OptimalArgs),
    /// Both solvers at once (as `solve combined`)
    #[command(after_help = COMMANDS)]
    Combined(CombinedArgs),
}

/// The commands, after the options in `--help`.
pub const COMMANDS: &str = "\
Commands (one per line on stdin; `#` starts a comment):
  solve SCRAMBLE|PATTERN [OPTIONS]
                   Solve a position (stopping the running solve first), printing each better
                   bound and, when it ends, the result
  random [SEED] [OPTIONS]
                   Solve a random position (its pattern is printed first)
  stop             Stop the running solve: its result is the best found so far
  status           Whether a solve is running, for how long, and its bounds so far
  wait [SECONDS]   Wait until the running solve ends (at most SECONDS; for scripts)
  help [COMMAND]   List the commands, or a command's options
  quit, exit       Stop the running solve and exit (so does the end of the input)
Given here, the options that `solve` takes (`help solve` lists them) are the defaults of
every solve.";

/// `interactive two-phase`.
#[derive(clap::Args)]
pub struct TwoPhaseArgs {
    #[command(flatten)]
    input: PositionArgs,
    #[command(flatten)]
    job: TwoPhaseJob,
    /// Number of worker threads (default: all cores)
    #[arg(short = 'j', long, help_heading = "Search")]
    threads: Option<usize>,
    /// Pruning-table size: larger tiers search fewer nodes. Without it: the largest tier whose
    /// tables are all in the table directory
    #[arg(long, value_enum, help_heading = "Tables")]
    tier: Option<Tier>,
    #[command(flatten)]
    tables: TableArgs,
    #[command(flatten)]
    output: SessionOutput,
}

/// `interactive optimal`.
#[derive(clap::Args)]
pub struct OptimalArgs {
    #[command(flatten)]
    input: PositionArgs,
    #[command(flatten)]
    job: OptimalJob,
    /// Number of worker threads (default: all cores)
    #[arg(short = 'j', long, help_heading = "Search")]
    threads: Option<usize>,
    /// Table size: larger tiers search fewer nodes. Without it: the largest tier whose tables
    /// are all in the table directory
    #[arg(long, value_enum, help_heading = "Tables")]
    tier: Option<OptTier>,
    #[command(flatten)]
    tables: TableArgs,
    #[command(flatten)]
    output: SessionOutput,
}

/// `interactive combined`.
#[derive(clap::Args)]
pub struct CombinedArgs {
    #[command(flatten)]
    input: PositionArgs,
    #[command(flatten)]
    job: CombinedJob,
    #[command(flatten)]
    setup: CombinedSetup,
    #[command(flatten)]
    output: SessionOutput,
}

/// What a session prints besides results.
#[derive(clap::Args)]
#[command(next_help_heading = "Output")]
struct SessionOutput {
    /// Print only each solve's final solution (one line), and nothing on stderr but errors
    #[arg(short, long, conflicts_with = "verbose")]
    quiet: bool,
    /// Also print the solver's statistics after each solve and, for a scramble, whether the
    /// solution also solves the pure puzzle (every centre its own piece)
    #[arg(short, long)]
    verbose: bool,
}

/// How `solve` reads its position.
#[derive(clap::Args, Clone, Debug)]
#[command(next_help_heading = "Input")]
struct PositionArgs {
    /// The scramble is a solution: solve the position it solves (as `solve --inverse`)
    #[arg(long)]
    inverse: bool,
    #[command(flatten)]
    usual: UsualArgs,
}

impl PositionArgs {
    /// These options over the session's defaults `d`.
    fn over(&self, d: &PositionArgs) -> PositionArgs {
        PositionArgs {
            inverse: self.inverse || d.inverse,
            usual: UsualArgs {
                usual: self.usual.usual.clone().or_else(|| d.usual.usual.clone()),
            },
        }
    }
}

/// The options of a method's solves: given to `solve` and `random`, and at the start of the
/// session as the defaults of every solve.
trait SolveArgs: clap::Args + Clone + Send + Sync {
    /// The solver's settings.
    type Limits: Send;
    /// These options over the session's defaults `d`: a value given here wins, and a switch is
    /// on if either has it.
    #[must_use]
    fn over(&self, d: &Self) -> Self;
    /// `--fixed-orientation`.
    fn fixed_orientation(&self) -> bool;
    /// The solver's settings; an error if the options do not go together.
    fn limits(&self) -> Result<Self::Limits, Error>;
}

/// `-t` and `-l` over the session's defaults `d`.
fn limits_over(a: &LimitArgs, d: &LimitArgs) -> LimitArgs {
    LimitArgs {
        time: a.time.or(d.time),
        max_length: a.max_length.or(d.max_length),
    }
}

/// The options of a two-phase solve.
#[derive(clap::Args, Clone, Debug)]
struct TwoPhaseJob {
    #[command(flatten)]
    limits: LimitArgs,
    /// Stop after this many solutions (as `solve two-phase -n`)
    #[arg(short = 'n', long, value_name = "N", help_heading = "Limits")]
    max_solutions: Option<u64>,
    /// Go straight for an optimal solution (as `solve two-phase --optimal`): no solution is
    /// shown until the optimal length is reached. Not with -l or -n
    #[arg(long, help_heading = "Search")]
    optimal: bool,
    /// End in the orientation the puzzle was scrambled from (as `solve --fixed-orientation`).
    /// Face turns only
    #[arg(long, help_heading = "Search")]
    fixed_orientation: bool,
}

impl SolveArgs for TwoPhaseJob {
    type Limits = tp::Limits;

    fn over(&self, d: &Self) -> Self {
        TwoPhaseJob {
            limits: limits_over(&self.limits, &d.limits),
            max_solutions: self.max_solutions.or(d.max_solutions),
            optimal: self.optimal || d.optimal,
            fixed_orientation: self.fixed_orientation || d.fixed_orientation,
        }
    }

    fn fixed_orientation(&self) -> bool {
        self.fixed_orientation
    }

    fn limits(&self) -> Result<tp::Limits, Error> {
        if self.optimal && (self.limits.max_length.is_some() || self.max_solutions.is_some()) {
            return Err("--optimal cannot be used with -l or -n".into());
        }
        solve::two_phase_limits(&self.limits, self.max_solutions, self.optimal, None)
    }
}

/// The options of an optimal solve.
#[derive(clap::Args, Clone, Debug)]
struct OptimalJob {
    #[command(flatten)]
    limits: LimitArgs,
    /// Print up to this many solutions of the optimal length (as `solve optimal -n`)
    #[arg(short = 'n', long, value_name = "N", help_heading = "Limits")]
    max_solutions: Option<u64>,
    /// Skip the iterations below this depth (as `solve optimal --start-depth`): a solution
    /// found is not proven optimal
    #[arg(long, value_name = "MOVES", help_heading = "Search")]
    start_depth: Option<usize>,
    /// End in the orientation the puzzle was scrambled from (as `solve --fixed-orientation`).
    /// Face turns only
    #[arg(long, help_heading = "Search")]
    fixed_orientation: bool,
}

impl SolveArgs for OptimalJob {
    type Limits = opt::Limits;

    fn over(&self, d: &Self) -> Self {
        OptimalJob {
            limits: limits_over(&self.limits, &d.limits),
            max_solutions: self.max_solutions.or(d.max_solutions),
            start_depth: self.start_depth.or(d.start_depth),
            fixed_orientation: self.fixed_orientation || d.fixed_orientation,
        }
    }

    fn fixed_orientation(&self) -> bool {
        self.fixed_orientation
    }

    fn limits(&self) -> Result<opt::Limits, Error> {
        solve::optimal_limits(&self.limits, self.max_solutions, self.start_depth)
    }
}

/// The options of a combined solve.
#[derive(clap::Args, Clone, Debug)]
struct CombinedJob {
    #[command(flatten)]
    limits: LimitArgs,
    /// The two-phase solver goes straight for an optimal solution (as `solve combined
    /// --optimal`)
    #[arg(long, help_heading = "Search")]
    optimal: bool,
    /// End in the orientation the puzzle was scrambled from (as `solve --fixed-orientation`).
    /// Face turns only
    #[arg(long, help_heading = "Search")]
    fixed_orientation: bool,
}

impl SolveArgs for CombinedJob {
    type Limits = combined::Config;

    fn over(&self, d: &Self) -> Self {
        CombinedJob {
            limits: limits_over(&self.limits, &d.limits),
            optimal: self.optimal || d.optimal,
            fixed_orientation: self.fixed_orientation || d.fixed_orientation,
        }
    }

    fn fixed_orientation(&self) -> bool {
        self.fixed_orientation
    }

    fn limits(&self) -> Result<combined::Config, Error> {
        solve::combined_config(&self.limits, self.optimal, None)
    }
}

/// A command of a session (the first word of a line names it).
#[derive(Parser)]
#[command(multicall = true, help_template = "{all-args}")]
struct Line<O: SolveArgs> {
    #[command(subcommand)]
    cmd: Command<O>,
}

#[derive(clap::Subcommand)]
enum Command<O: SolveArgs> {
    /// Solve a position (stopping the running solve first), printing each better bound and,
    /// when it ends, the result
    Solve {
        /// A scramble or a pattern, as for `omelettehedron solve`
        #[arg(required = true, value_name = "SCRAMBLE|PATTERN")]
        position: Vec<String>,
        #[command(flatten)]
        input: PositionArgs,
        #[command(flatten)]
        job: O,
    },
    /// Solve a random position (its pattern is printed first)
    Random {
        /// The seed: the position of `solve --random 1 --seed SEED` (default: a random seed,
        /// printed)
        seed: Option<u64>,
        #[command(flatten)]
        job: O,
    },
    /// Stop the running solve: its result is the best found so far
    Stop,
    /// Whether a solve is running, for how long, and its bounds so far
    Status,
    /// Wait until the running solve ends (for scripts)
    Wait {
        /// Wait at most this long
        #[arg(value_name = "SECONDS", value_parser = parse_seconds)]
        seconds: Option<Duration>,
    },
    /// Stop the running solve and exit (so does the end of the input)
    #[command(visible_alias = "exit")]
    Quit,
}

/// A number of seconds (`wait`).
fn parse_seconds(s: &str) -> Result<Duration, String> {
    let x: f64 = s.parse().map_err(|e| format!("{e}"))?;
    Duration::try_from_secs_f64(x).map_err(|e| e.to_string())
}

/// Run `interactive`.
pub fn run(method: Method) -> Result<(), Error> {
    match method {
        Method::TwoPhase(a) => two_phase(&a),
        Method::Optimal(a) => optimal(&a),
        Method::Combined(a) => both(&a),
    }
}

/// How much the solves of a session print.
fn detail(out: &SessionOutput) -> Detail {
    Detail {
        quiet: out.quiet,
        verbose: out.verbose,
        stats: out.verbose,
        // (the session prints it)
        header: false,
        // (the solver would print them past the console)
        iterations: false,
    }
}

/// The session's defaults: an error if they do not go together.
fn check_defaults<O: SolveArgs>(input: &PositionArgs, o: &O, moves: MoveSet) -> Result<(), Error> {
    parse_usual(input.usual.usual.as_deref())?;
    checked(o, moves).map(drop)
}

/// The solver's settings of `o`, if they go together with each other and with the move set.
fn checked<O: SolveArgs>(o: &O, moves: MoveSet) -> Result<O::Limits, Error> {
    if o.fixed_orientation() && moves != MoveSet::FACE {
        return Err(combined::ORIENTATION_ERROR.into());
    }
    o.limits()
}

/// Size rayon's global pool (`-j`): a two-phase or optimal session loads its tables and runs
/// its solves on it.
fn global_pool(threads: Option<usize>) -> Result<(), Error> {
    if let Some(n) = threads {
        rayon::ThreadPoolBuilder::new()
            .num_threads(n)
            .build_global()?;
    }
    Ok(())
}

/// `interactive two-phase`.
fn two_phase(a: &TwoPhaseArgs) -> Result<(), Error> {
    let t0 = Instant::now();
    let moves = a.tables.move_set();
    check_defaults(&a.input, &a.job, moves)?;
    global_pool(a.threads)?;
    let quiet = a.output.quiet;
    let dir = table_dir(a.tables.tables.as_deref());
    let tier = two_phase_tier(a.tier, &dir, moves, "--tier", quiet)?;
    let d = detail(&a.output);
    with_two_phase!(&a.tables, tier, quiet, |t| {
        let solve = |job: &Job, limits: &tp::Limits, text: &Text, tracker: &Tracker| {
            solve::two_phase_one(&t, job, limits, None, d, text, tracker);
            Ok(())
        };
        let s = Session {
            input: &a.input,
            job: &a.job,
            moves,
            source: Source::TwoPhase,
            quiet,
            start: t0,
        };
        session(&s, &solve)
    })
}

/// `interactive optimal`.
fn optimal(a: &OptimalArgs) -> Result<(), Error> {
    let t0 = Instant::now();
    let moves = a.tables.move_set();
    check_defaults(&a.input, &a.job, moves)?;
    global_pool(a.threads)?;
    let quiet = a.output.quiet;
    let dir = table_dir(a.tables.tables.as_deref());
    let tier = optimal_tier(a.tier, &dir, moves, "--tier", quiet)?;
    let d = detail(&a.output);
    let t = optimal_tables(&a.tables, tier, quiet)?;
    with_bounds!(&t, |b| {
        let solve = |job: &Job, limits: &opt::Limits, text: &Text, tracker: &Tracker| {
            solve::optimal_one(&b, job, limits, None, d, text, tracker)
        };
        let s = Session {
            input: &a.input,
            job: &a.job,
            moves,
            source: Source::Optimal,
            quiet,
            start: t0,
        };
        session(&s, &solve)
    })
}

/// `interactive combined`.
fn both(a: &CombinedArgs) -> Result<(), Error> {
    let t0 = Instant::now();
    let tables = &a.setup.tables;
    let moves = tables.move_set();
    check_defaults(&a.input, &a.job, moves)?;
    let quiet = a.output.quiet;
    let plan = a.setup.plan(quiet, a.output.verbose)?;
    let pools = (pool(Some(plan.tp_threads))?, pool(Some(plan.opt_threads))?);
    let d = detail(&a.output);
    with_two_phase!(tables, plan.tier, quiet, |t| {
        let ot = optimal_tables(tables, plan.opt_tier, quiet)?;
        with_bounds!(&ot, |b| {
            let both = Both {
                t: &t,
                b: &b,
                pools: &pools,
            };
            let solve = |job: &Job, cfg: &combined::Config, text: &Text, tracker: &Tracker| {
                solve::combined_one(&both, job, cfg, d, text, tracker)
            };
            let s = Session {
                input: &a.input,
                job: &a.job,
                moves,
                source: Source::TwoPhase,
                quiet,
                start: t0,
            };
            session(&s, &solve)
        })
    })
}

/// A session's defaults and settings, the same for every method.
struct Session<'a, O> {
    input: &'a PositionArgs,
    job: &'a O,
    moves: MoveSet,
    /// the solver whose bounds a [`Tracker`] takes by default
    source: Source,
    quiet: bool,
    /// when the session started (before the tables were loaded)
    start: Instant,
}

/// Solve one position with the session's solver: its settings, where its text goes, and the
/// tracker that follows it.
type Solver<'a, L> = &'a (dyn Fn(&Job, &L, &Text, &Tracker) -> Result<(), Error> + Sync);

/// Read and run commands until `quit` or the end of stdin, solving with `solve`.
fn session<O: SolveArgs>(s: &Session<O>, solve: Solver<O::Limits>) -> Result<(), Error> {
    let console = Arc::new(Console {
        tty: std::io::stdin().is_terminal() && std::io::stderr().is_terminal(),
        state: Mutex::new(Prompt::default()),
    });
    if !s.quiet {
        console.err(&format!(
            "ready ({:.1} s); commands: solve SCRAMBLE|PATTERN, random [SEED], stop, status, \
             wait, help, quit",
            s.start.elapsed().as_secs_f64()
        ));
    }
    std::thread::scope(|scope| {
        let mut running: Option<Running> = None;
        let mut lines = std::io::stdin().lock().lines();
        let ended = loop {
            console.prompt();
            let line = lines.next();
            console.idle();
            let line = match line {
                Some(Ok(line)) => line,
                None => break Ok(()),
                // (the line is skipped)
                Some(Err(e)) if e.kind() == std::io::ErrorKind::InvalidData => {
                    console.err("error: the line is not UTF-8");
                    continue;
                }
                Some(Err(e)) => break Err(e),
            };
            let Some(cmd) = parse::<O>(&line, &console) else {
                continue;
            };
            let next = match cmd {
                Command::Solve {
                    position,
                    input,
                    job,
                } => s.position(&position.join(" "), &input, &job),
                Command::Random { seed, job } => s.random(seed, &job),
                Command::Stop => {
                    match running.take() {
                        Some(r) if !r.handle.is_finished() => r.finish(),
                        _ => console.out("no solve running"),
                    }
                    continue;
                }
                Command::Status => {
                    match &running {
                        Some(r) if !r.handle.is_finished() => console.out(&r.status()),
                        _ => console.out("no solve running"),
                    }
                    continue;
                }
                Command::Wait { seconds } => {
                    if let Some(r) = &running {
                        let until = seconds.and_then(|t| Instant::now().checked_add(t));
                        while !r.handle.is_finished() && until.is_none_or(|u| Instant::now() < u) {
                            std::thread::sleep(Duration::from_millis(5));
                        }
                    }
                    continue;
                }
                Command::Quit => break Ok(()),
            };
            match next {
                Ok((job, limits)) => {
                    if let Some(r) = running.take() {
                        r.finish();
                    }
                    // (here, so that it comes before anything printed after this command)
                    if !s.quiet {
                        console.out(&format!("# {}", job.label));
                    }
                    running = start(scope, solve, &console, s.source, job, limits);
                }
                Err(e) => console.err(&format!("error: {e}")),
            }
        };
        if let Some(r) = running.take() {
            r.finish();
        }
        ended.map_err(|e| format!("reading stdin: {e}").into())
    })
}

/// The command of a line, if it has one (errors and help go to `console`).
fn parse<O: SolveArgs>(line: &str, console: &Console) -> Option<Command<O>> {
    // (`#` starts a comment; quotes around a scramble are dropped)
    let line = line.split('#').next().unwrap_or_default().replace('"', " ");
    let words: Vec<&str> = line.split_whitespace().collect();
    let first = words.first()?;
    let unknown = || {
        console.err(&format!(
            "error: unknown command '{first}' ('help' lists the commands)"
        ));
    };
    if first.starts_with('-') {
        unknown();
        return None;
    }
    match Line::<O>::try_parse_from(&words) {
        Ok(l) => Some(l.cmd),
        Err(e) if e.kind() == clap::error::ErrorKind::InvalidSubcommand => {
            unknown();
            None
        }
        Err(e) => {
            let text = e.render().to_string();
            if e.use_stderr() {
                console.err(text.trim_end());
            } else {
                console.out(text.trim_end());
            }
            None
        }
    }
}

impl<O: SolveArgs> Session<'_, O> {
    /// The position of `solve TEXT` and its solver's settings.
    fn position(
        &self,
        text: &str,
        input: &PositionArgs,
        job: &O,
    ) -> Result<(Job, O::Limits), Error> {
        let input = input.over(self.input);
        let usual = parse_usual(input.usual.usual.as_deref())?;
        let job_args = job.over(self.job);
        let limits = checked(&job_args, self.moves)?;
        let mut job = read_position(text, input.inverse, usual)?;
        if job_args.fixed_orientation() {
            job.orientation = Some(solve::target_frame(&job)?);
        }
        Ok((job, limits))
    }

    /// The position of `random [SEED]` and its solver's settings.
    fn random(&self, seed: Option<u64>, job: &O) -> Result<(Job, O::Limits), Error> {
        let job_args = job.over(self.job);
        let limits = checked(&job_args, self.moves)?;
        let seed = seed.unwrap_or_else(|| u64::from(rand::random::<u32>()));
        let cube = random_positions(1, seed)
            .pop()
            .ok_or("no random position")?;
        let name = format!("random (seed {seed})");
        let job = Job {
            label: format!("{name}: {}", pattern::format(&pattern::of_cube(&cube))),
            name: Some(name),
            cube,
            frame: Frame::identity(),
            moves: None,
            pattern: None,
            orientation: job_args.fixed_orientation().then(Frame::identity),
        };
        Ok((job, limits))
    }
}

/// A solve running in the background.
struct Running<'scope> {
    title: String,
    tracker: Arc<Tracker>,
    handle: ScopedJoinHandle<'scope, ()>,
}

impl Running<'_> {
    /// Stop the solve (if it still runs) and wait until it has printed its result.
    fn finish(self) {
        if !self.handle.is_finished() {
            self.tracker.halt();
        }
        // (a solve that panicked has nothing more to print)
        let _ = self.handle.join();
    }

    /// The `status` line: the time, the bounds so far and the position.
    fn status(&self) -> String {
        let (upper, lower) = self.tracker.bounds();
        let at = |f: Found| format!("({} at {:.3} s)", f.source.name(), f.time);
        let mut s = format!("running for {:.3} s", self.tracker.elapsed());
        match upper {
            Some(u) => {
                let _ = write!(s, ", upper {} {}", u.length, at(u));
            }
            None => s += ", no solution yet",
        }
        if let Some(l) = lower {
            let _ = write!(s, ", lower {} {}", l.length, at(l));
        }
        let _ = write!(s, ": {}", self.title);
        s
    }
}

/// Start solving `job` with `solve` on a thread of `scope`, its text going to `console`.
fn start<'scope, 'env, L: Send + 'scope>(
    scope: &'scope Scope<'scope, 'env>,
    solve: Solver<'env, L>,
    console: &Arc<Console>,
    source: Source,
    job: Job,
    limits: L,
) -> Option<Running<'scope>> {
    let tracker = Arc::new(Tracker::new(source));
    let title = job.title().to_string();
    let text = Text::lines(console.sink());
    let (t, c) = (Arc::clone(&tracker), Arc::clone(console));
    let work = move || {
        if let Err(e) = solve(&job, &limits, &text, &t) {
            c.err(&format!("error: {e}"));
        }
    };
    match std::thread::Builder::new()
        .name("solve".into())
        .spawn_scoped(scope, work)
    {
        Ok(handle) => Some(Running {
            title,
            tracker,
            handle,
        }),
        Err(e) => {
            console.err(&format!("error: cannot start a thread: {e}"));
            None
        }
    }
}

/// The output of a session: whole lines, from any thread. On a terminal, the `> ` prompt (on
/// stderr, so that stdout holds only results) is redrawn below the lines printed while it is
/// shown.
struct Console {
    tty: bool,
    state: Mutex<Prompt>,
}

/// The prompt's state.
#[derive(Default)]
struct Prompt {
    /// on the screen
    shown: bool,
    /// a command is being waited for
    waiting: bool,
}

impl Console {
    fn print(&self, err: bool, text: &str) {
        let mut st = self.state.lock().unwrap_or_else(PoisonError::into_inner);
        let mut e = std::io::stderr().lock();
        if st.shown {
            let _ = write!(e, "\r\x1b[K");
            st.shown = false;
        }
        // (write errors are ignored: a closed stdout ends the process, see `main`)
        if err {
            let _ = writeln!(e, "{text}");
        } else {
            let _ = e.flush();
            let mut o = std::io::stdout().lock();
            let _ = writeln!(o, "{text}");
            let _ = o.flush();
        }
        if self.tty && st.waiting {
            let _ = write!(e, "> ");
            st.shown = true;
        }
        let _ = e.flush();
    }

    /// A line (or lines) of stdout.
    fn out(&self, text: &str) {
        self.print(false, text);
    }

    /// A line (or lines) of stderr.
    fn err(&self, text: &str) {
        self.print(true, text);
    }

    /// A [`Text`] sink to this console.
    fn sink(self: &Arc<Self>) -> Sink {
        let c = Arc::clone(self);
        Arc::new(move |err, line| c.print(err, line))
    }

    /// Wait for a command (showing the prompt on a terminal).
    fn prompt(&self) {
        let mut st = self.state.lock().unwrap_or_else(PoisonError::into_inner);
        st.waiting = true;
        if self.tty && !st.shown {
            let mut e = std::io::stderr().lock();
            let _ = write!(e, "> ");
            let _ = e.flush();
            st.shown = true;
        }
    }

    /// Not waiting for a command any more: one was read (the terminal's echo of its newline
    /// ended the prompt's line), or the input ended (the prompt is erased).
    fn idle(&self) {
        let mut st = self.state.lock().unwrap_or_else(PoisonError::into_inner);
        if st.shown {
            let mut e = std::io::stderr().lock();
            let _ = write!(e, "\r\x1b[K");
            let _ = e.flush();
        }
        *st = Prompt::default();
    }
}
