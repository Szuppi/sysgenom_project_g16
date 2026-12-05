This repository will be used to conduct and document the steps of a bulk RNAseq analysis workflow for a master's level university course called _Systems Genomics_.

### Repository Structure & Rules
The general structure of the repository is described in `README.md`. This document, however, describes only those parts of the repo that will be committed. The rest are as follows:
- The `data` folder, in addition to the gitignored data, also contains a `context` folder (and a corresponding markdown file for orientation) holding lecture files and other relevant documents. Pelasae read these as well as per the instructions in `data/context/RESOURCES.md`.
- The `pres` folder will hold our presentation locally; it will not be pushed.
- `progress_notes` contains markdown files that document work performed by different members of the team in order to coordinate progress among us. These progress notes are split according to whether they correspond to preliminary or final results. In both of these folders, there is an `agent_logs.md` file. Please always write everything into this folder that a new agent would require to know all the context you know and be able to continue working from exactly where you left off. <br>
In addition, in `progress_notes/prompts`, we would like to document all prompts that we used to communicate with agents. Therefore, please whenever a conversation is finished (i.e., a prompt is answered), save the transcript of the chat and also indicate what model was used and also what skills (if any) were used. Please organize this in a clear manner and give names and dates to the chats saved to ensure easy navigation. The folder is also split by teammates. Therefore, please always ask in chat which teammate you are interacting with and write the prompt into the corresponding folder.
- If any changes are made in the repo that should be recorded in one or more markdown files, please always record these in the markdown files. Note, however, that if you want to edit the main `README.md`, always notify the user about this and tell them what the edits are and why you made the changes (also be ready to revert them if the user says so).
- The repository uses the `sysgenomics` conda environment.

### Commit Practice

- Commit messages should be one sentence long, one liners. They should be clear, informative, feel human-written, and there must not be a co-author agent!
- Commits should occur frequently enough to allow for great flexibility of the codebase and each commit message to be as simple as described above. Therefore, please commit after any implemented feature, functionality, or fix has been implemented, describing what was implemented.
