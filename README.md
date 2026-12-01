# Virtual Lab

[![PyPI - Python Version](https://img.shields.io/pypi/pyversions/virtual-lab)](https://badge.fury.io/py/virtual-lab)
[![PyPI version](https://badge.fury.io/py/virtual-lab.svg)](https://badge.fury.io/py/virtual-lab)
[![Downloads](https://pepy.tech/badge/virtual-lab)](https://pepy.tech/project/virtual-lab)
[![license](https://img.shields.io/github/license/zou-group/virtual-lab.svg)](https://github.com/zou-group/virtual-lab/blob/main/LICENSE.txt)

![Virtual Lab](https://github.com/zou-group/virtual-lab/raw/main/images/virtual_lab_architecture.png)

The **Virtual Lab** is an AI-human collaboration for science research. In the Virtual Lab, a human researcher works with a team of large language model (LLM) **agents** to perform scientific research. Interaction between the human researcher and the LLM agents occurs via a series of **team meetings**, where all the LLM agents discuss a scientific agenda posed by the human researcher, and **individual meetings**, where the human researcher interacts with a single LLM agent to solve a particular scientific task.

Please see our paper [The Virtual Lab of AI agents designs new SARS-CoV-2 nanobodies](https://www.nature.com/articles/s41586-025-09442-9) for more details on the Virtual Lab and an application to nanobody design for SARS-CoV-2.

If you use the Virtual Lab, please cite our work as follows:

Swanson, K., Wu, W., Bulaong, N.L. et al. The Virtual Lab of AI agents designs new SARS-CoV-2 nanobodies. *Nature* (2025). https://doi.org/10.1038/s41586-025-09442-9


## Virtual Lab for nanobody design

As a real-world demonstration, we applied the Virtual Lab to design nanobodies for one of the latest variants of SARS-CoV-2 (see [nanobody_design](https://github.com/zou-group/virtual-lab/tree/main/nanobody_design)). The Virtual Lab built a computational pipeline consisting of [ESM](https://www.science.org/doi/10.1126/science.ade2574), [AlphaFold-Multimer](https://www.biorxiv.org/content/10.1101/2021.10.04.463034v2), and [Rosetta](https://rosettacommons.org/software/) and used it to design 92 nanobodies that were experimentally validated.

Please see the notebook [nanobody_design/run_nanobody_design.ipynb](https://github.com/zou-group/virtual-lab/blob/main/nanobody_design/run_nanobody_design.ipynb) for an example of how to use the Virtual Lab to create agents and run team and individual meetings.


## Installation

The Virtual Lab can be installed using pip or by cloning the repo and installing the required packages. Installation should only take a couple of minutes.

Optionally, first create a conda environment.

```bash
conda create -y -n virtual_lab python=3.14
conda activate virtual_lab
```

The Virtual Lab can be installed via pip.

```bash
pip install virtual-lab
```

To install the latest version of the Virtual Lab locally, clone the repo and then install the package.

```bash
git clone https://github.com/zou-group/virtual_lab.git
cd virtual_lab
pip install -e .
```


## OpenAI API Key

The Virtual Lab currently uses GPT-5.2 from OpenAI by default. Save your OpenAI API key as the environment variable `OPENAI_API_KEY`. For example, add `export OPENAI_API_KEY=<your_key>` to your `.bashrc` or `.bash_profile`.


## OpenAI-compatible local clients

To use an already installed local model through Ollama's
[OpenAI-compatible API](https://docs.ollama.com/api/openai-compatibility), pass an
explicit client to `run_meeting`. This does not change the default OpenAI setup.
For individual meetings, also configure the critic's model; otherwise the
standard scientific critic still requests its default OpenAI model name.

```python
from copy import copy
from pathlib import Path
from openai import OpenAI
from virtual_lab.agent import Agent
from virtual_lab.prompts import SCIENTIFIC_CRITIC
from virtual_lab.run_meeting import run_meeting

model = "<your-installed-local-model>"
client = OpenAI(base_url="http://localhost:11434/v1/", api_key="ollama")
researcher = Agent("Researcher", "Research methods", "Evaluate an idea",
                   "Propose a cautious research plan", model=model)
critic = copy(SCIENTIFIC_CRITIC)
critic.model = model
run_meeting(
    meeting_type="individual",
    agenda="Discuss a research question and identify limitations.",
    save_dir=Path("local_meeting"),
    team_member=researcher,
    critic=critic,
    client=client,
    num_rounds=1,
    pubmed_search=False,
)
```

Use a model already available on your local server; this example does not install
or download one. The placeholder API key above is ignored by a local Ollama
server. For team meetings, configure each team member and the team lead with
available model names; the `critic` argument is unused in team meetings.

Only the OpenAI-compatible subset supported by the selected server/model is
available. Tool support and context limits vary; start without PubMed tools.
The existing token counter is an OpenAI-oriented estimate, and an unrecognized
model produces an unknown-cost warning rather than a local cost measurement.
Local model quality and scientific conclusions are not equivalent to those of
the default model. This configuration has offline routing checks; an actual
Ollama meeting has not been validated here.
