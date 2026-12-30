# Follow-up on reproducing the physical probe addresses

The first consistency check between FieldCraft and the direct meridian
reads failed on the stepped shaft. At the six nominally matching settings
the principal values sampled on the original CAD coordinates rounded to
nine decimals differ from reads on the analytic meridian. The largest
differences are 0.203 MPa (coarsest setting) and 0.019 MPa (last setting),
above 0.01 MPa. Work and counts match. Those discrepancies will stay in
the results.

Before repeating these six reads, fix the second list of positions to
the literal triples in the published case, in millimetres. All nine are
in the azimuth-zero symmetry plane, a shared patch boundary. Use the
same parent solver and order as in the direct sweeps. Record the parent,
the parameter tuple and the reconstructed position of both the analytic
and stored coordinates, without trying different perturbations. Apply
the unchanged 0.01 MPa principal consistency check at the stored
coordinates only. Keep the more extensive analytic meridian sampling
for accuracy and the explicit parent pairs for the separate trace test.
This comparison does not recalibrate the peak or local accuracy goals.
