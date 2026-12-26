## Files

- `main.tex`, `main.pdf`: the paper.
- `check1.py`, `check1.txt`: an exact small simulation of the Yoshida-Kitaev decoder (in its Grover form) on Haar random unitaries, with the guessing weight and the lower bound.
- `guess.py`, `guess.json`, `guess.txt`: guessing probabilities of the hole from the early radiation for Haar random unitaries, the upper bound used in the paper and the pretty good measurement.
- `yk_more.py`, `yk_more.json`, `yk_more.txt`: three further simulations of the same decoder (the spread over 60 unitaries, the dependence on the size of the late radiation, and the dependence on the size of the diary). It imports `check1.py`.
- `make_figs.py`: draws the figures as TikZ files in `figs/` and writes the numbers quoted in the text to `numbers.json`, from `check1.txt`, `guess.json` and `yk_more.json`.

## Running

Python 3 with NumPy. `python check1.py > check1.txt`, `python guess.py`, `python yk_more.py`, then `python make_figs.py`. The random seeds are fixed in the scripts.
