# mdflow MCP server

The `mcp` extra installs `mdflow-mcp`, a Model Context Protocol (MCP) server for calling mdflow stages from Claude Code.

## install + register

```bash
conda activate mdflow
pip install -e '.[mcp]'        # from the repository root; adds the `mcp` runtime
claude mcp add mdflow -- mdflow-mcp
```

Claude can now call the tools below over stdio.

## tools

All 10 tools require `config_path` and accept optional `workdir` and `replica`. Additional optional inputs are listed per tool below.

| name | extra inputs | what it does |
| --- | --- | --- |
| `status` | — | report which stages have outputs |
| `prepare` | — | prepare the topology (`a_top`) |
| `minimize` | — | minimize the system (`b_min`) |
| `equilibrate` | — | equilibrate the system (`c_eq`) |
| `rest_pr` | — | run restrained MD (`d_rest_pr`; skipped without restraints or if disabled) |
| `pre_pr` | — | gradually release restraints (`e_pre_pr`; skipped without restraints or if disabled) |
| `production` | — | run production MD (`f_pr`) |
| `mmpbsa` | — | run MM/PBSA (`g_mmpbsa`; skipped for membrane systems) |
| `run` | `from_stage`, `to_stage`, `force` | full pipeline (mirrors CLI `run`) |
| `render_submit_script` | `site`, `jobname`, `from_stage`, `to_stage` | return the submit script text without submitting |

The server's stdout carries only the MCP messages: the output of pmemd, tleap,
and MMPBSA.py goes to stderr or to files in the stage directory, and a tool
returns its result when the stage ends. For multi-hour jobs, prefer
`render_submit_script` and submit with your configured scheduler (`qsub`, `sbatch`, etc.), or use CLI `mdflow submit`, rather than running in-process.

## non-goals

- The MCP server does not submit to the scheduler itself. Render the script
  and submit with your site's scheduler command (or run CLI `mdflow submit`).
- Trajectory analysis is not exposed as MCP tools. Use CLI `mdflow analyze`, `mdflow sample`, and `mdflow report` ([analysis.md](analysis.md)), or `cpptraj` / MDAnalysis directly.
