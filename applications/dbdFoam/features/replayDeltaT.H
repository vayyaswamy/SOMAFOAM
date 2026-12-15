// Phase-resolved replay (createReplay.H): before and during a record the full solver lands
// on every period boundary, so that a record starts and ends there.
if (rpActive && rpMode != 2)
{
    const scalar rpNow = runTime.value();
    const scalar rpNext = (std::floor(rpNow/rpT + 1e-9) + 1)*rpT;
    if (rpNext - rpNow > rpTol) { deltaTNew = min(deltaTNew, rpNext - rpNow); }
}
