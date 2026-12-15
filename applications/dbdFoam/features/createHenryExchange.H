// Henry's-law exchange of a well-stirred liquid (0D) with the gas above it
// (dbdFoamLiq only; henryExchange.H, henryDeltaT.H).  For every listed
// aqueous species i with gas partner density n_g(t) at the interface
//
//   d n_i/dt = (A/V) k_t (n_g(t) - n_i/H),   1/k_t = 4/(gamma vbar) + Delta/D_g
//
// with H the dimensionless Henry constant (c_aq/c_gas), so the liquid takes
// up the gas while n_i < H n_g and desolvates once it is oversaturated.  The
// exchange is applied implicitly after the chemistry of every step,
// n_i <- (n_i + f H n_g)/(1 + f), f = dt (A/V) k_t/H.  n_g(t) is a table
// (linear in time, held at the ends).  The step grows by `growth` up to
// deltaTMax and never exceeds the spacing of the tables around t, so plasma
// on/off switches are resolved by the table itself.  controlDict:
//
//   henryExchange
//   {
//       active        yes;
//       areaPerVolume 1000;          // A/V [1/m], 1 mm deep water
//       growth        1.2;
//       species
//       {
//           O3aq { H 0.235; kt 0.05; table ((0 1e21) (10 1e21) (10.001 1e19)); }
//       }
//   }
//
// With `gas <name>;` in a species entry the exchange is not applied here:
// the gas partner is a species of the liquid mechanism, set to n_g(t) at
// every step, and the exchange is the pair of reactions
// gas -> gas + aq (A = (A/V) k_t) and aq -> sink (A = (A/V) k_t/H) written by
// liquid0d.py, so the stiff integrator of the chemistry carries it together
// with the reactions.  (Applied after the chemistry, saturation within 0.1 ms
// of NO2 against 4 ms steps cut nitrate by 64% in job 414489.)
const dictionary hxDict
(
    runTime.controlDict().found("henryExchange")
  ? runTime.controlDict().subDict("henryExchange") : dictionary()
);
const bool hxActive = hxDict.lookupOrDefault<Switch>("active", false);
const scalar hxAV = hxDict.lookupOrDefault<scalar>("areaPerVolume", 0);
const scalar hxGrowth = hxDict.lookupOrDefault<scalar>("growth", 1.2);
labelList hxSpecies(0), hxGasSp(0);
scalarList hxH(0), hxKt(0), hxUptake(0);
List<List<Tuple2<scalar, scalar> > > hxTable(0);
scalar hxDtPrev = runTime.deltaTValue();
if (hxActive)
{
    const dictionary& sd = hxDict.subDict("species");
    const wordList names(sd.toc());
    forAll(names, k)
    {
        const dictionary& d = sd.subDict(names[k]);
        const label n = hxSpecies.size() + 1;
        hxSpecies.setSize(n, composition.species()[names[k]]);
        hxH.setSize(n, readScalar(d.lookup("H")));
        hxKt.setSize(n, readScalar(d.lookup("kt")));
        hxUptake.setSize(n, 0.0);
        hxGasSp.setSize
        (
            n,
            d.found("gas") ? label(composition.species()[word(d.lookup("gas"))]) : label(-1)
        );
        hxTable.setSize(n);
        hxTable[n - 1] = List<Tuple2<scalar, scalar> >(d.lookup("table"));
        Info<< "henryExchange: " << names[k] << " H " << hxH[n - 1] << " kt "
            << hxKt[n - 1] << " m/s, " << hxTable[n - 1].size() << " table points" << endl;
    }
}
// n_g of table s at time t, and the spacing of the table around t
auto hxGas = [&](const label s, const scalar t, scalar& spacing)
{
    const List<Tuple2<scalar, scalar> >& tb = hxTable[s];
    spacing = GREAT;
    if (t <= tb[0].first()) { return tb[0].second(); }
    for (label j = 1; j < tb.size(); j++)
    {
        if (t <= tb[j].first())
        {
            const scalar h = tb[j].first() - tb[j - 1].first();
            spacing = h;
            const scalar w = (t - tb[j - 1].first())/max(h, VSMALL);
            return tb[j - 1].second() + w*(tb[j].second() - tb[j - 1].second());
        }
    }
    return tb[tb.size() - 1].second();
};
