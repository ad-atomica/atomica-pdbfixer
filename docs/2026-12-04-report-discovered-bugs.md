# Report newly discovered bugs

## Intent

Reserve new GitHub issues for bugs that need follow-up outside the current PR or PR stack. Give maintainers evidence they can use to verify each reported failure.

## References

The fork's contribution rules before this change are in [AGENTS.md at `600f491`](https://github.com/ad-atomica/atomica-pdbfixer/blob/600f491/AGENTS.md).

## Commit rationale

| Commit | What changed | Why it was needed |
| --- | --- | --- |
| `docs: require evidence when reporting new bugs` | Added the bug-reporting rule to `AGENTS.md`. | Agents need to know when to file an issue and what evidence to include. |

## Reapplying after an upstream update

Check the root `AGENTS.md` for the duplicate search, the condition for filing outside the current PR or PR stack, the `gh-issue-create` skill, and the evidence requirement. Restore any missing part in the contribution rules.

## Verification

Run `git grep -n gh-issue-create 600f491 -- AGENTS.md` and `git grep -n gh-issue-create HEAD -- AGENTS.md`. The baseline has no match. On the changed branch, the rule requires a search of open and closed issues. It calls for a new issue with evidence only when the bug needs a separate follow-up and no existing issue covers it.
