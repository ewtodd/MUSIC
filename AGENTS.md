# MUSIC — notes for agents
# Mandatory Rules
<!---->
## In all languages
<!---->
- Prefer slightly verbose, self-explanatory code over terse code that needs
  comments to be understood.
- Keep comments to only what explains something non-obvious.
This governs
  inline commentary inside function bodies.
  Doxygen blocks on public
  declarations are exempt and have their own rules under "API documentation
  (Doxygen)" below.
- Never embed a literal `\n` inside a string or print argument.
A line break
  is always its own explicit statement.
  In C++/ROOT, use
  `std::cout << ... << std::endl;`.
  In Python, split output into separate
  `print()` calls, and use a bare `print()` for a blank line rather than
  appending `\n`.
<!---->
- `analysis/<dataset>/sim_control/*.toml` are Remix-MUSIC-Sim controls (tracked,
  along with the `sim_root_files/` `.srim` and TALYS `.tab` reference tables).
  They follow that repo's strict schema (its README, "Strict TOML control
  schema"); validate with `musicsim --check <file>`. When the simulator's schema
  changes, migrate them by hand. `.githooks/pre-commit` canonicalizes staged
  controls via `scripts/format-controls` (idempotent, whitespace-only); to change
  one value use `scripts/edit-control <file> <section.key> <value>` so the diff
  is a single line instead of a whole-file reformat.
- `RemixSim` reads `sim_control/` (`RemixSim::ControlDir`). It uses only each
  control's `output = ".../traces_<iso>_<tag>.root"` line, loads
  `analysis/<dataset>/sim_root_files/traces_<iso>_<tag>.root`, and stops if two
  controls cover the same reaction and strip.
- Excitation, angular, and branch-weight choices in those controls are physics
  decisions for ewt.
## Nix
<!---->
- Always use flakes and flake-based commands (`nix run`, `nix shell`, etc.).
  Never use the old `nix-shell` approach.
- If you are confused, stop and ask for help.
This is especially critical in
  Nix.
- Follow the existing style of the surrounding modules.
- `utils` (Analysis-Utilities) is a pinned flake input. Bump it with
  `nix flake lock --update-input utils`, never by hand-editing the lock
  file.
<!---->
## C++ / ROOT
<!---->
- Use ROOT data types, and pick the *correct* one for the actual need rather
  than defaulting blindly: `Int_t` for ordinary ints, `Long64_t` for entry
  counts and large/64-bit values, `Double_t` for floating point, `TString`
  for string convenience, and so on.
  Match the width and signedness the code
  actually requires.
- Do not use modern C++ features: no `auto`, no smart pointers, no
  range-based (`for (x : c)`) iteration.
  Use explicit types and classic
  indexed/iterator loops.
- Lambdas are permitted where they are short, local, and improve readability
  over the alternatives: sort comparators defined next to the std::sort call,
  thread workers whose explicit parameter lists would be longer and harder to
  scan than an inline capture.
  A lambda that spans more than about 5 lines or
  captures by reference outside an immediately obvious scope (e.g. stored in a
  std::function returned from the function) should still be a named function.
  When in doubt, write a named function.
- In performance-critical code, always gate logging behind a compile- or
  run-time toggle so it can be disabled.
  The `std::endl` flush is therefore
  never a concern on hot paths.
<!---->
## Python
<!---->
- In Python that uses ROOT, never use matplotlib.
Look at nearby files for the
  established plotting approach, or ask which is preferred.
<!---->
## Explanations
<!---->
- For non-trivial changes, explain thoroughly what changed and why.
Do not
  over-summarize or truncate the reasoning.
  Trivial edits can stay terse.
<!---->
## Commits
<!---->
- A Conventional Commits summary line with scope (`feat(73Ge): …`,
  `fix(78mBr): …`, `docs: …`), a blank line, then a body that explains
  what changed and why.
- Agent commits: `--author="son-of-anton-bot <307402699+son-of-anton-bot@users.noreply.github.com>"`.
- End an agent commit's body with a `Model:` trailer naming the model 
  that wrote it: son-of-anton instances use `$SOA_MODEL` (e.g. `Model:   radiance/qwen3.8-27b`); other agents give their own model ID
  (e.g. `Model: claude-opus-5-5`).
- A `pre-commit` hook in `.githooks/` clang-formats staged C/C++ with
  `LLVM, BreakStringLiterals: false` and re-stages the result.
  `BreakStringLiterals` is deliberately off, so do not reformat string
  literals by hand.
