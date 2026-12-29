# Vol Smile Pricer

![tests](https://github.com/jacksonfraser-aero/vol-smile-pricer/actions/workflows/tests.yml/badge.svg)

This continues my IB Extended Essay, where I derived Black-Scholes and pointed out its biggest limitation: it assumes volatility is constant. Here I built the standard pricer, measured how far real option prices are from that assumption (the "smile"), fitted a curve to it, and then tested what hedging with the wrong volatility actually costs.

## Structure

1. Black-Scholes closed-form pricer, binomial tree, and the Greeks - the baseline model
2. Pull an options chain and back out implied vol per strike using Newton-Raphson
3. Curve fitting to the smile (quadratic-in-strike), checked for arbitrage against a lognormal mixture
4. Run a delta-hedge using flat vol or smile-implied vol and look at the P&L

## Stack

C++ for the pricer, binomial tree, Greeks, and the hedging simulation. Python for pulling data, solving for implied vol, and fitting the smile. Research in Python, engine in C++.

## Results

### Volatility smile

AAPL options chain, expiry 2026-08-28 (~26 days to expiry), spot $308.91. Filtered down to roughly 31 liquid call strikes (open interest > 5, within 70%-130% of spot). For each strike, inverted the Black-Scholes call using Newton-Raphson to find market-implied volatility.

IV was between about 0.27 at the near-the-money strikes (~315-320) up to about 0.41 at the wings (strikes 250 and 400) - a difference of about 14 vol points on a single underlying and expiry. True BS would make this a flat line; in reality, each strike prices in a different vol, directly contradicting the assumptions on which the derivation in my essay is based.

Fit a quadratic-in-strike curve to the smile:

$$IV(K) = 2.267419 \times 10^{-5} \cdot K^2 - 1.468070 \times 10^{-2} \cdot K + 2.6491$$

RMSE of 0.0139 (1.4 vol pts) on the ~31 market-implied points.

### Checking the quadratic for arbitrage

A quadratic in strike is easy to fit but nothing stops it implying prices that allow arbitrage. To check, I also fitted the lognormal mixture of Brigo and Mercurio (2002), where each call price is a weighted average of Black-Scholes prices, so the smile it gives is arbitrage-free by construction (`src/fit_mixture.py`). I then checked every fit using the risk-neutral density implied by the second derivative of the call price in strike, on strikes from 50% to 150% of spot.

| Fit | Parameters | RMSE (vol pts) | Worst error (vol pts) | Inside bid-ask | Arbitrage |
|---|---|---|---|---|---|
| Quadratic | 3 | 1.39 | 4.30 | 29/31 | Call prices rise with strike from K = 399.50 |
| Lognormal mixture, 2 components | 3 | 1.99 | 5.54 | 22/31 | None |
| Shifted mixture, shift left free | 4 | 1.29 | 3.64 | 29/31 | None |

A third component and a non-negative shift both converged to the same fit as two components. With the shift left free, the fit keeps improving as the shift goes towards minus infinity, where the model turns into a mixture of normals and allows a small chance (about 3 in a billion) of a negative stock price, so I don't count it as a better model.

So the quadratic fits the quoted strikes better, but it breaks at the top end, where it curves upward and calls get dearer as the strike rises. The hedge below uses K = 350, well inside the range where the quadratic is arbitrage-free. Fits and densities at `plots/mixture_vs_quadratic.png`.

### P&L of the delta-hedge: flat vol and smile-implied vol

Simulated hedge of a short AAPL call, K=350, on the 19 trading days of AAPL closes before I pulled the options chain, used as a stand-in for the option's remaining life (the option had not expired when I ran this). The two hedges sell the option at the same market price (the smile-implied vol at K=350). They only differ in the vol they use for the delta calculation:

- **Flat vol (0.27):** the constant volatility that my essay's model assumes
- **Smile-implied vol (0.288):** the implied volatility that my fitted smile produces at K=350

| | Final P&L |
|---|---|
| Flat vol hedge | $0.497 |
| Smile-implied vol hedge | $0.508 |

My initial take on this comparison had the smile hedge ending up $0.24 ahead, but it was an apples-to-oranges comparison: each hedger sold the option at its own vol, so the smile hedger received about $0.23 more premium at the start. That premium difference amounted to roughly 95% of the gap. At the same selling price, the gap on this path is $0.012.

One path won't tell you much, so I repeated this comparison over 2,000 simulated GBM paths (19 rebalances, same random paths for both hedges), once with the smile vol as the true realised vol, once with the flat vol as the truth:

| Realised vol | Smile less flat, average P&L (SE) | P&L std dev ratio (smile / flat) |
|---|---|---|
| 0.288 (smile is right) | -0.0071 (0.0054) | 0.961 |
| 0.270 (flat is right) | -0.0063 (0.0050) | 1.010 |

The hedge vol makes no measurable difference to the average P&L: both differences are within about 1.3 standard errors of zero. Hedging at the true vol does reduce the dispersion of P&L, as theory expects, but only by 1 to 4%, since with 19 rebalances the noise from discrete hedging (P&L standard deviation of ~1.0) is much larger than the effect of a 1.8 vol point difference. In practice, P&L depends on the premium relative to realised vol: when the option is written at 0.288 and the stock realises 0.27, both hedges make about $0.20 on average.

So for this strike, at daily rebalancing, a 1.8 vol point difference in the hedge vol made no measurable difference to average P&L, while the premium mattered. The simulated paths have constant volatility, so this says nothing about how the smile itself moves, which is where a real smile hedge would differ.

Fitted smile at `plots/vol_smile_fitted.png`. Full hedging path at `plots/hedge_pnl_comparison.png`. Monte Carlo results at `data/mc_hedge_comparison.csv` (run `build/mc_hedge_comparison`).

## Testing

There is a Catch2 suite (`tests/`, run with `cmake -S . -B build && cmake --build build && ctest --test-dir build --output-on-failure`) on the C++ side that tests invariants and not hand-picked values:

- **Convergence rate:** binomial European prices converge to Black-Scholes at first order (error × N is bounded from N=50 to 4000)
- **Put-call parity:** $C - P = S - Ke^{-rT}$ for Black-Scholes and binomial prices
- **No-arbitrage bounds:** calls and puts lie within the model-free bounds for an entire grid of strikes, expiries and vols
- **Greeks vs finite differences:** delta, gamma, vega, theta and rho correspond to the central finite differences of the price at ITM, ATM and OTM strikes
- **Self-financing hedge:** at each rebalance, cash changes only by the interest earned plus the cost of the delta trade
- **P&L vs rebalancing frequency:** with realised vol equal to pricing vol, the P&L dispersion from hedging gets smaller with more frequent rebalancing

That self-financing test caught a real bug: the hedger was being rebalanced before interest was earned, so every trade earned interest for the interval before it actually happened. Moving the order of events brought the final P&L numbers down by around half a cent.

A separate test checks that premium vol and hedge vol can be set independently, which guards the fix for the premium contamination in my original flat vs smile comparison (explained in the hedging results above).

The lognormal mixture has its own pytest suite (`tests/python/test_lognormal_mixture.py`): a single component reproduces Black-Scholes, prices satisfy put-call parity and the no-arbitrage bounds, the density is non-negative and integrates to one, and a zero shift reproduces the unshifted mixture exactly.

## Limitations

- The smile uses calls only, so strikes below spot are in-the-money calls rather than out-of-the-money puts, which are usually the better-quoted side there.
- One expiry, one underlying, and one snapshot of the chain, pulled on a weekend, so the mid prices are the previous close.
- AAPL options are American and AAPL pays dividends; the Black-Scholes inversion ignores both.
- The Python fits use 25/365 years to expiry and the C++ hedge uses 26/365; this moves the numbers slightly and is next to fix.

## Status

Phases 1 to 4 are finished, plus a Monte Carlo check of the hedging comparison and an arbitrage check of the smile fit.