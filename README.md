PrimerHybridizationMap.py

17-11-2026 22:45 IST

Written for the aPCR suite, Laboratory of Nanobiology, IISc Bangalore, INDIA

What This Script Does

The script takes a circular DNA sequence, a forward primer, a reverse primer and the reaction
conditions. It scores every gapless register of each primer against both strands of the circle,
converts the free energies into equilibrium occupancies at the stated primer and template
concentrations, and writes one self-contained interactive HTML page. The page draws the circle as
concentric annuli with one lane per primer on each strand. The reader can change the display
threshold, hide a primer or a strand, zoom to a position, and open the alignment behind every
coloured arc, extension threat and seed.

Strand and Frame Convention

The sequence as supplied is the (+) strand. Position 1 sits at 12 o'clock and the (+) strand runs
5'->3' clockwise. Nucleotide i of the (-) ring is the base paired to (+) nucleotide i, so the (-)
strand runs 5'->3' anticlockwise. A primer binds the (+) strand when it is complementary to it,
which means it reads identical to the (-) strand. For register r the primer lies antiparallel over
(+) coordinates r .. r+n-1. The energy routine takes the primer 5'->3' as seq and the base that
physically opposes each primer position as seq2:
  binding the (+) strand   primer base k faces (+) base r+n-k
  binding the (-) strand   primer base k faces the complement of (+) base r+k-1
A forward primer reads like the (+) strand, so its cognate site lies on the (-) strand. A reverse
primer is the reverse complement of the (+) strand, so its cognate site lies on the (+) strand.
With a perfect match the energy routine reduces to the nearest-neighbour sum of a fully paired duplex.

Scoring

1. Survey. A register is scored only when it holds at least SurveyRun contiguous Watson-Crick pairs.
   The survey is exhaustive over the registers of both strands. A register whose longest run is
   under 3 holds at most one nearest-neighbour stack and is never stable.
2. Best sub-duplex. Every contiguous stretch of a register that starts and ends on a Watson-Crick
   pair and holds at least one Watson-Crick stack is scored. The register reports its most stable
   stretch and the ring colours only the nucleotides that stretch spans. Unpaired primer overhangs
   carry no energy, because dangling-end terms are outside the model.
3. Energy of a stretch. Watson-Crick stacks, helix initiation keyed on the closing pair and the
   terminal A-T term are taken from SantaLucia and Hicks (2004) Table 1 (unified parameters of
   SantaLucia 1998). An isolated internal mismatch takes the Table 2 increment, with measured
   enthalpy and entropy from Allawi and SantaLucia (1997, 1998) and Peyret et al. (1999). A run of
   two or more mismatches closed by Watson-Crick pairs is one internal loop and takes Equation 12:
   the Table 4 length term for 2k unpaired nucleotides (linear interpolation between tabulated
   sizes, Jacobson-Stockmayer extrapolation with coefficient 2.44 beyond 30) plus the terminal
   mismatch increment at each closure. The loop term is purely entropic and scales as T/310.15.
   A mismatch at a helix end is a terminal mismatch and takes the terminal-mismatch increment
   instead of a Table 2 step.
4. Salt. The Owczarzy et al. (2004, 2008) correction is applied as an entropy shift, with the
   enthalpy and the GC fraction taken from the fully paired duplex of the same sequence, so that
   mismatched registers are not credited with spurious stability. Free Mg2+ follows from Mg.dNTP
   chelation with Ka = 3E4 per molar. A dNTP concentration of zero marks the bivalent value as free
   Mg2+ already, and it is then used as given. That is the form in which the search engine hands its
   buffer-speciated salt triple (monovalent, free Mg2+, dNTP of zero) to its salt functions, so the map
   and the search can be run on the same ions. The page names the source of the salt values. The script
   can also compute that triple itself from a polymerase buffer (see Buffer and Enzyme Salt Route).
5. Cache. Scores are cached by primer segment and opposing bases.

Melting Temperature of a Site

A primer over a template site is bimolecular, so it has no melting temperature until a
concentration is named. Occupancy is theta = K f/(1 + K f), so theta = 1/2 is K f = 1 and
dG(Tm) = R Tm ln(f), with f the free primer. Since dG(T) is linear in T for a fixed structure, dH
and dS follow from the same duplex evaluated at Ta and Ta + dTm, and Tm = dH/(dS + R ln f). Two
temperatures are reported, one for the free-edge optimum that colours the ring and one for the
3'-reachable duplex on which the threat circles are scored.

Equilibrium and Display Cutoff

Each scored register is a site with K = exp(-dG/RT). Each primer has its own mass balance,

      [P]0 = f + sum over sites of [T] K f/(1 + K f),

summed over the strands physically present: the (+) strand alone for a circular ssDNA template,
both strands for dsDNA. The excess primer and the limiting primer of an asymmetric reaction
therefore have different free concentrations and different display cutoffs. Registers are treated
as independent sites, which is sound while little primer is bound at sites other than the cognate
site. The total bound fraction is reported. The independence warning tests the off-target part
alone, because a saturated cognate site is the intended binding and not a failure of the approximation.
A site is displayed when theta >= theta_min, which is the same statement as
dG <= -RT ln[theta_min/((1 - theta_min) f)]. Both primers share one DeltaG colour axis, so a given
shade means the same free energy in every lane; the hue names the primer.

Extension Threats

Occupancy does not say whether the polymerase can extend. Taq carries no 3'->5' exonuclease and
does not extend a primer whose 3' terminus lies outside the duplex (Huang et al. 1992). A site is a
threat when the duplex reachable from the 3' end, with the right edge pinned at the outermost pair
within EndTol bases of the terminus, has theta*epsilon >= ThreatFactor*theta_min. The efficiency
epsilon is read from the table of Rejali et al. (2018) at the distance of each mismatch from the
3' end (measured at 0, 1, 2, 4, 6, 8 and 10 bases, interpolated in log10 between them), and the
smallest value applies. The cognate site is excluded. A second perfect match is not the cognate and is listed as a threat. A
proofreading polymerase (class weak or strong) removes unpaired 3' overhangs and excises a
mispaired terminus (New England Biolabs), so every epsilon becomes 1 and EndTol widens to the whole
primer. Whether trimming outruns dissociation is kinetics and is not modelled.

Exact-Complement Seeds

Two combinatorial criteria, kept apart from the energies. A 3'-terminal run of Seed3Len perfect
pairs nucleates a duplex and leaves a paired 3'-OH. An internal run of SeedIntLen pairs lies wholly
inside primer positions 1..n-1 and holds primer at the locus until an exonuclease trims it. No
free energy is quoted for a run on its own, because helix initiation charged at both ends makes a
short run read positive. The cognate site is excluded.

Buffer and Enzyme Salt Route

With --buffer-enzyme or --buffer-recipe the script resolves the salts as LocalPrimerSearchEngine does
(EnzymeBuffers, IonSpeciation, ionLumping), and --monv and --biv are not used. Without either option the
three typed totals are used as before, and the two routes are never mixed.

1. Recipe. An enzyme key selects the 1x vendor buffer of TakaraTaq, AccuStartHiFi, DeepVent, LongAmp or TaqIT
   (AccuStartII does not disclose its buffer and is refused). Buffers sold without Mg take it from the vial.
   --extra-mg adds magnesium as sulfate or acetate (--extra-mg-salt). The enzyme aliquot carries storage
   salts (KCl, NaCl, (NH4)2SO4) in proportion to its fraction of the tube (--enzyme-fraction, --no-carry-over).
   A hand-typed recipe (--buffer-recipe, in mM) takes its Mg from --biv and its dNTP from --dntp.
2. Speciation. Twelve components (Mg, Na, K, Li, NH3, Tris, SO4, OAc, dNTP, EDTA, Cl, H) form 28 species.
   Association constants follow the van't Hoff equation with a constant heat capacity change from their 25 C
   values. Activity coefficients follow the Davies equation, with the Debye-Huckel slope taken from the
   Malmberg and Maryott permittivity of water at the working temperature. Ionic strength is iterated to
   convergence, and each pass solves the mass balances by damped Newton steps in the logarithm of the free
   component. The vendor pH holds at 25 C. The proton content so fixed is carried to the working
   temperature, where Tris is a weaker acid, so a Tris buffer of pH 8.3 at 25 C reads near 7.5 at 60 C.
   Ions are speciated at --ion-temp, 60 C by default, as in the search engine.
3. Reading of the vendor pH. The default is the whole tube at the vendor pH (--ph-basis mixture), closed
   to electroneutrality with the titrant anion, or with Na+ when anions are in excess. The alternative
   (component) puts the vendor pH on the Tris stock alone. The Tm difference between the two readings is
   reported, and a difference above 1.76 C adds a warning. Each dNTP brings --na-per-dntp sodium counter-ions
   (default 4).
4. Salt triple. The effective monovalent is the weighted sum of free Na+, K+, Li+, NH4+ and TrisH+ (weights
   --weight-k and so on, default 1). The triple handed to every salt function is this effective monovalent,
   the free Mg2+ and a dNTP of zero, since the chelation is already in the speciation. The Mg.dNTP constant
   is 3E4 per molar, and the sensitivity check of the next section re-runs the speciation at 1E4 and 1E5.
5. Constants not measured. The NH4SO4- association is taken equal to that of NaSO4- and KSO4-
   (--scale-nh4so4), and the MgSO4 and NaSO4- association enthalpies are zero (--dh-mgso4, --dh-naso4, in
   J/mol). A working temperature above 50 C extrapolates the sulfate-pair and Tris constants, which the
   script says on the page.
6. Checks. --list-enzymes prints the buffers. --selftest runs 25 identities and reference values
   (electroneutrality, the vendor pH recovered at 25 C, free Mg2+ of LongAmp, refusals).

Sensitivity of the Salt Term to the Mg.dNTP Constant

The association constant of Mg.dNTP is held at 3E4 per molar at every temperature. Near
stoichiometry the free Mg2+ depends strongly on it, and the constant then sets the result. The
script evaluates the free Mg2+ at Ka = 1E4 and 1E5 per molar and converts the difference into a
spread of the amplicon melting temperature with the Wetmur salt form,
16.6 |log10(m1/(1 + 0.7 m1)) - log10(m2/(1 + 0.7 m2))|, where m is the von Ahsen monovalent
equivalent [Mon] + 120 sqrt([Mg2+ free] in mmol/L), taken in mol/L. A spread above 1.76 C, the
standard error of the von Ahsen fit, adds a warning. On the typed-totals route the check is skipped when
the dNTP is zero, because no chelation is computed in that case. On the buffer route the speciation
supplies the free Mg2+ at Ka = 1E4 and 1E5 per molar.

Amplicon

When one primer has its cognate site on the (-) strand and the other on the (+) strand, the
amplicon runs clockwise from the 5' end of the first to the 5' end of the second and is drawn as an
arc inside the (-) ring.

References

  SantaLucia J Jr, Hicks D (2004) Annu Rev Biophys Biomol Struct 33:415-440. doi:10.1146/annurev.biophys.32.110601.141800
      
  SantaLucia J Jr (1998) Proc Natl Acad Sci USA 95:1460-1465. doi:10.1073/pnas.95.4.1460
  
  Owczarzy R et al. (2004) Biochemistry 43:3537-3554. doi:10.1021/bi034621r
  
  Owczarzy R et al. (2008) Biochemistry 47:5336-5353. doi:10.1021/bi702363u
  
  Allawi HT, SantaLucia J Jr (1997) Biochemistry 36:10581-10594. doi:10.1021/bi962590c
  
  Peyret N et al. (1999) Biochemistry 38:3468-3477. doi:10.1021/bi9825091
  
  Huang MM, Arnheim N, Goodman MF (1992) Nucleic Acids Res 20:4567-4573. doi:10.1093/nar/20.17.4567
  
  Rejali NA, Moric E, Wittwer CT (2018) Clin Chem 64:801-809. doi:10.1373/clinchem.2017.282285
  
  Veneziano R et al. (2018) Sci Rep 8:6548. doi:10.1038/s41598-018-24677-5
  
  von Ahsen N, Wittwer CT, Schutz E (2001) Clin Chem 47:1956-1961. doi:10.1093/clinchem/47.11.1956
  
  Wetmur JG (1991) Crit Rev Biochem Mol Biol 26:227-259. doi:10.3109/10409239109114069
  
  Davies CW (1962) Ion Association. Butterworths, London.
  
  Malmberg CG, Maryott AA (1956) J Res Natl Bur Stand 56:1-8.
  
  Goldberg RN, Kishore N, Lennen RM (2002) J Phys Chem Ref Data 31:231-370. doi:10.1063/1.1416902
  
  Kratsis S, Hefter G, May PM (2001) J Solution Chem 30:19-29. doi:10.1023/A:1005201825524
  
  Capewell SG, Hefter G, May PM (1999) Talanta 49:25-30. doi:10.1016/S0039-9140(98)00346-4
  
  Bates RG, Hetzer HB (1961) J Phys Chem 65:667-671.
  
  Emerson K, Russo RC, Lund RE, Thurston RV (1975) J Fish Res Board Can 32:2379-2383.
  
  Stellwagen E, Muse JM, Stellwagen NC (2011) Biochemistry 50:3084-3094.
  
  Vendor product sheets of the reaction buffers (TaKaRa Taq, Quantabio AccuStart Taq HiFi, NEB Deep Vent (exo-) and LongAmp Taq, Enzymatics TaqIT), as collected in EnzymeBuffers.m. The AccuStart II buffer is not disclosed.
  
  M13mp18 reference sequence, GenBank X02513.1. https://www.ncbi.nlm.nih.gov/nuccore/X02513.1
