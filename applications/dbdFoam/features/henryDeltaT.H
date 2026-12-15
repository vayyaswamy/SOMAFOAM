// Step of the Henry exchange, see createHenryExchange.H
if (hxActive && hxSpecies.size())
{
    scalar lim = hxGrowth*hxDtPrev;
    forAll(hxSpecies, s)
    {
        scalar sp;
        hxGas(s, runTime.value(), sp);
        lim = min(lim, sp);
        hxGas(s, runTime.value() + deltaTNew, sp);
        lim = min(lim, sp);
    }
    deltaTNew = min(deltaTNew, lim);
    hxDtPrev = deltaTNew;
}
