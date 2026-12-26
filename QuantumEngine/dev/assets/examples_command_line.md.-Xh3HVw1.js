import{_ as n,o as a,c as p,ao as i}from"./chunks/framework.BlxJsvfP.js";const o=JSON.parse('{"title":"The command line","description":"","frontmatter":{},"headers":[],"relativePath":"examples/command_line.md","filePath":"examples/command_line.md","lastUpdated":null}'),l={name:"examples/command_line.md"};function e(t,s,c,h,r,k){return a(),p("div",null,[...s[0]||(s[0]=[i(`<h1 id="The-command-line" tabindex="-1">The command line <a class="header-anchor" href="#The-command-line" aria-label="Permalink to &quot;The command line {#The-command-line}&quot;">​</a></h1><p>The program <code>quantum_engine</code> runs an input file: <code>quantum_engine run water.inp</code>. This example calls the function behind it, <code>QuantumEngine.CLI.run_command</code>, which returns the exit code. The command prints the log to the terminal and writes it to <code>water.log</code> beside the input file; the script runs it in the input&#39;s folder and shows the file.</p><div class="language-julia vp-adaptive-theme"><button title="Copy Code" class="copy"></button><span class="lang">julia</span><pre class="shiki shiki-themes github-light github-dark vp-code" tabindex="0"><code><span class="line"><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">using</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;"> QuantumEngine</span></span>
<span class="line"></span>
<span class="line"><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">dir </span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">=</span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;"> mktempdir</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">()</span></span>
<span class="line"><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">path </span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">=</span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;"> joinpath</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">(dir, </span><span style="--shiki-light:#032F62;--shiki-dark:#9ECBFF;">&quot;water.inp&quot;</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">)  </span><span style="--shiki-light:#6A737D;--shiki-dark:#6A737D;"># the command runs in \`dir\`, so the log shows the bare file name</span></span>
<span class="line"><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;">write</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">(</span></span>
<span class="line"><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">    path, </span><span style="--shiki-light:#032F62;--shiki-dark:#9ECBFF;">&quot;&quot;&quot;</span></span>
<span class="line"><span style="--shiki-light:#032F62;--shiki-dark:#9ECBFF;">    method rhf</span></span>
<span class="line"><span style="--shiki-light:#032F62;--shiki-dark:#9ECBFF;">    basis sto-3g</span></span>
<span class="line"><span style="--shiki-light:#032F62;--shiki-dark:#9ECBFF;">    geometry angstrom</span></span>
<span class="line"><span style="--shiki-light:#032F62;--shiki-dark:#9ECBFF;">    O  0.000  0.000  0.117</span></span>
<span class="line"><span style="--shiki-light:#032F62;--shiki-dark:#9ECBFF;">    H  0.000  0.757 -0.469</span></span>
<span class="line"><span style="--shiki-light:#032F62;--shiki-dark:#9ECBFF;">    H  0.000 -0.757 -0.469</span></span>
<span class="line"><span style="--shiki-light:#032F62;--shiki-dark:#9ECBFF;">    end</span></span>
<span class="line"><span style="--shiki-light:#032F62;--shiki-dark:#9ECBFF;">    &quot;&quot;&quot;</span></span>
<span class="line"><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">);</span></span>
<span class="line"></span>
<span class="line"><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">code </span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">=</span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;"> cd</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">(() </span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">-&gt;</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;"> QuantumEngine</span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">.</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">CLI</span><span style="--shiki-light:#D73A49;--shiki-dark:#F97583;">.</span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;">run_command</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">([</span><span style="--shiki-light:#032F62;--shiki-dark:#9ECBFF;">&quot;run&quot;</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">, </span><span style="--shiki-light:#032F62;--shiki-dark:#9ECBFF;">&quot;water.inp&quot;</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">]), dir)</span></span>
<span class="line"><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;">println</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">(</span><span style="--shiki-light:#032F62;--shiki-dark:#9ECBFF;">&quot;exit code: &quot;</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">, code)</span></span>
<span class="line"><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;">print</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">(</span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;">read</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">(</span><span style="--shiki-light:#005CC5;--shiki-dark:#79B8FF;">joinpath</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">(dir, </span><span style="--shiki-light:#032F62;--shiki-dark:#9ECBFF;">&quot;water.log&quot;</span><span style="--shiki-light:#24292E;--shiki-dark:#E1E4E8;">), String))</span></span></code></pre></div><div class="language- vp-adaptive-theme"><button title="Copy Code" class="copy"></button><span class="lang"></span><pre class="shiki shiki-themes github-light github-dark vp-code" tabindex="0"><code><span class="line"><span>quantum_engine 0.1.0: water.inp, 1 threads</span></span>
<span class="line"><span></span></span>
<span class="line"><span>╔═══════════════════════╗</span></span>
<span class="line"><span>║  CALCULATION SUMMARY  ║</span></span>
<span class="line"><span>╚═══════════════════════╝</span></span>
<span class="line"><span></span></span>
<span class="line"><span>Method:       RHF</span></span>
<span class="line"><span>Basis Set:    sto-3g</span></span>
<span class="line"><span>Electrons:    10</span></span>
<span class="line"><span>Multiplicity: 1</span></span>
<span class="line"><span>Charge:       0</span></span>
<span class="line"><span>Dispersion:   None</span></span>
<span class="line"><span>Run Mode:     SinglePoint</span></span>
<span class="line"><span>Convergence:  1.0e-6</span></span>
<span class="line"><span>Acceleration: CPU</span></span>
<span class="line"><span></span></span>
<span class="line"><span>Initial Geometry (Bohr)</span></span>
<span class="line"><span>-----------------------</span></span>
<span class="line"><span></span></span>
<span class="line"><span>  Atom         X [Bohr]       Y [Bohr]       Z [Bohr]      X [Ang]        Y [Ang]        Z [Ang]</span></span>
<span class="line"><span>  ───────────────────────────────────────────────────────────────────────────────────────────────</span></span>
<span class="line"><span>   1 O        0.00000000     0.00000000     0.22109796     0.00000000     0.00000000     0.11700000</span></span>
<span class="line"><span>   2 H        0.00000000     1.43052268    -0.88628155     0.00000000     0.75700000    -0.46900000</span></span>
<span class="line"><span>   3 H        0.00000000    -1.43052268    -0.88628155     0.00000000    -0.75700000    -0.46900000</span></span>
<span class="line"><span></span></span>
<span class="line"><span>scf: J/K path PackedJK</span></span>
<span class="line"><span>SCF iter   1  E = -74.683992618846  ΔE = 0.000e0  ‖[F,P]‖ = 3.830e0  max|ΔP| = 6.667e-1</span></span>
<span class="line"><span>SCF iter   2  E = -74.924368228749  ΔE = 2.404e-1  ‖[F,P]‖ = 3.468e-1  max|ΔP| = 2.579e-1  DIIS</span></span>
<span class="line"><span>SCF iter   3  E = -74.962509095537  ΔE = 3.814e-2  ‖[F,P]‖ = 4.337e-2  max|ΔP| = 2.307e-2  DIIS</span></span>
<span class="line"><span>SCF iter   4  E = -74.962923208468  ΔE = 4.141e-4  ‖[F,P]‖ = 8.481e-3  max|ΔP| = 8.823e-3  DIIS</span></span>
<span class="line"><span>SCF iter   5  E = -74.962946675057  ΔE = 2.347e-5  ‖[F,P]‖ = 9.239e-5  max|ΔP| = 9.103e-5  DIIS</span></span>
<span class="line"><span>SCF iter   6  E = -74.962946679924  ΔE = 4.867e-9  ‖[F,P]‖ = 3.417e-5  max|ΔP| = 4.722e-5  DIIS</span></span>
<span class="line"><span>SCF iter   7  E = -74.962946680898  ΔE = 9.740e-10  ‖[F,P]‖ = 6.667e-6  max|ΔP| = 1.213e-5  DIIS</span></span>
<span class="line"><span>SCF iter   8  E = -74.962946680936  ΔE = 3.764e-11  ‖[F,P]‖ = 2.685e-7  max|ΔP| = 3.849e-7  DIIS</span></span>
<span class="line"><span></span></span>
<span class="line"><span>╔═════════════════╗</span></span>
<span class="line"><span>║  FINAL RESULTS  ║</span></span>
<span class="line"><span>╚═════════════════╝</span></span>
<span class="line"><span></span></span>
<span class="line"><span>  Total Energy:      -74.962946680936 Hartree</span></span>
<span class="line"><span></span></span>
<span class="line"><span></span></span>
<span class="line"><span>Final Coordinates (Bohr/Angstrom)</span></span>
<span class="line"><span>---------------------------------</span></span>
<span class="line"><span></span></span>
<span class="line"><span>  Atom         X [Bohr]       Y [Bohr]       Z [Bohr]      X [Ang]        Y [Ang]        Z [Ang]</span></span>
<span class="line"><span>  ───────────────────────────────────────────────────────────────────────────────────────────────</span></span>
<span class="line"><span>   1 O        0.00000000     0.00000000     0.22109796     0.00000000     0.00000000     0.11700000</span></span>
<span class="line"><span>   2 H        0.00000000     1.43052268    -0.88628155     0.00000000     0.75700000    -0.46900000</span></span>
<span class="line"><span>   3 H        0.00000000    -1.43052268    -0.88628155     0.00000000    -0.75700000    -0.46900000</span></span>
<span class="line"><span></span></span>
<span class="line"><span></span></span>
<span class="line"><span>ORBITAL ENERGIES</span></span>
<span class="line"><span>----------------</span></span>
<span class="line"><span></span></span>
<span class="line"><span>  Orbital      Energy [Eh]      Energy [eV]      Occupancy</span></span>
<span class="line"><span>  ───────────────────────────────────────────────────────</span></span>
<span class="line"><span>     1         -20.241762        -550.8064        2.0 </span></span>
<span class="line"><span>     2          -1.268361         -34.5139        2.0 </span></span>
<span class="line"><span>     3          -0.617863         -16.8129        2.0 </span></span>
<span class="line"><span>     4          -0.452999         -12.3267        2.0 </span></span>
<span class="line"><span>     5          -0.391243         -10.6463        2.0  (HOMO)</span></span>
<span class="line"><span>     6           0.605576          16.4786        0.0  (LUMO)</span></span>
<span class="line"><span>     7           0.742245          20.1975        0.0 </span></span>
<span class="line"><span></span></span>
<span class="line"><span></span></span>
<span class="line"><span>POPULATION ANALYSIS (Atomic Charges)</span></span>
<span class="line"><span>------------------------------------</span></span>
<span class="line"><span></span></span>
<span class="line"><span>  Atom         Mulliken Charge       Löwdin Charge</span></span>
<span class="line"><span>  ──────────────────────────────────────────────────</span></span>
<span class="line"><span>   1 O             -0.366239             -0.253314</span></span>
<span class="line"><span>   2 H              0.183119              0.126657</span></span>
<span class="line"><span>   3 H              0.183119              0.126657</span></span>
<span class="line"><span></span></span>
<span class="line"><span></span></span>
<span class="line"><span>DIPOLE MOMENT</span></span>
<span class="line"><span>-------------</span></span>
<span class="line"><span></span></span>
<span class="line"><span>  X:     0.000000 au</span></span>
<span class="line"><span>  Y:     0.000000 au</span></span>
<span class="line"><span>  Z:    -0.678943 au</span></span>
<span class="line"><span>  Total:     0.678943 au    (1.7257 Debye)</span></span>
<span class="line"><span></span></span>
<span class="line"><span>  Worker threads: 1</span></span>
<span class="line"><span>exit code: 0</span></span>
<span class="line"><span></span></span>
<span class="line"><span>╔═══════════════════════╗</span></span>
<span class="line"><span>║  CALCULATION SUMMARY  ║</span></span>
<span class="line"><span>╚═══════════════════════╝</span></span>
<span class="line"><span></span></span>
<span class="line"><span>Method:       RHF</span></span>
<span class="line"><span>Basis Set:    sto-3g</span></span>
<span class="line"><span>Electrons:    10</span></span>
<span class="line"><span>Multiplicity: 1</span></span>
<span class="line"><span>Charge:       0</span></span>
<span class="line"><span>Dispersion:   None</span></span>
<span class="line"><span>Run Mode:     SinglePoint</span></span>
<span class="line"><span>Convergence:  1.0e-6</span></span>
<span class="line"><span>Acceleration: CPU</span></span>
<span class="line"><span></span></span>
<span class="line"><span>Initial Geometry (Bohr)</span></span>
<span class="line"><span>-----------------------</span></span>
<span class="line"><span></span></span>
<span class="line"><span>  Atom         X [Bohr]       Y [Bohr]       Z [Bohr]      X [Ang]        Y [Ang]        Z [Ang]</span></span>
<span class="line"><span>  ───────────────────────────────────────────────────────────────────────────────────────────────</span></span>
<span class="line"><span>   1 O        0.00000000     0.00000000     0.22109796     0.00000000     0.00000000     0.11700000</span></span>
<span class="line"><span>   2 H        0.00000000     1.43052268    -0.88628155     0.00000000     0.75700000    -0.46900000</span></span>
<span class="line"><span>   3 H        0.00000000    -1.43052268    -0.88628155     0.00000000    -0.75700000    -0.46900000</span></span>
<span class="line"><span></span></span>
<span class="line"><span>scf: J/K path PackedJK</span></span>
<span class="line"><span>SCF iter   1  E = -74.683992618846  ΔE = 0.000e0  ‖[F,P]‖ = 3.830e0  max|ΔP| = 6.667e-1</span></span>
<span class="line"><span>SCF iter   2  E = -74.924368228749  ΔE = 2.404e-1  ‖[F,P]‖ = 3.468e-1  max|ΔP| = 2.579e-1  DIIS</span></span>
<span class="line"><span>SCF iter   3  E = -74.962509095537  ΔE = 3.814e-2  ‖[F,P]‖ = 4.337e-2  max|ΔP| = 2.307e-2  DIIS</span></span>
<span class="line"><span>SCF iter   4  E = -74.962923208468  ΔE = 4.141e-4  ‖[F,P]‖ = 8.481e-3  max|ΔP| = 8.823e-3  DIIS</span></span>
<span class="line"><span>SCF iter   5  E = -74.962946675057  ΔE = 2.347e-5  ‖[F,P]‖ = 9.239e-5  max|ΔP| = 9.103e-5  DIIS</span></span>
<span class="line"><span>SCF iter   6  E = -74.962946679924  ΔE = 4.867e-9  ‖[F,P]‖ = 3.417e-5  max|ΔP| = 4.722e-5  DIIS</span></span>
<span class="line"><span>SCF iter   7  E = -74.962946680898  ΔE = 9.740e-10  ‖[F,P]‖ = 6.667e-6  max|ΔP| = 1.213e-5  DIIS</span></span>
<span class="line"><span>SCF iter   8  E = -74.962946680936  ΔE = 3.764e-11  ‖[F,P]‖ = 2.685e-7  max|ΔP| = 3.849e-7  DIIS</span></span>
<span class="line"><span></span></span>
<span class="line"><span>╔═════════════════╗</span></span>
<span class="line"><span>║  FINAL RESULTS  ║</span></span>
<span class="line"><span>╚═════════════════╝</span></span>
<span class="line"><span></span></span>
<span class="line"><span>  Total Energy:      -74.962946680936 Hartree</span></span>
<span class="line"><span></span></span>
<span class="line"><span></span></span>
<span class="line"><span>Final Coordinates (Bohr/Angstrom)</span></span>
<span class="line"><span>---------------------------------</span></span>
<span class="line"><span></span></span>
<span class="line"><span>  Atom         X [Bohr]       Y [Bohr]       Z [Bohr]      X [Ang]        Y [Ang]        Z [Ang]</span></span>
<span class="line"><span>  ───────────────────────────────────────────────────────────────────────────────────────────────</span></span>
<span class="line"><span>   1 O        0.00000000     0.00000000     0.22109796     0.00000000     0.00000000     0.11700000</span></span>
<span class="line"><span>   2 H        0.00000000     1.43052268    -0.88628155     0.00000000     0.75700000    -0.46900000</span></span>
<span class="line"><span>   3 H        0.00000000    -1.43052268    -0.88628155     0.00000000    -0.75700000    -0.46900000</span></span>
<span class="line"><span></span></span>
<span class="line"><span></span></span>
<span class="line"><span>ORBITAL ENERGIES</span></span>
<span class="line"><span>----------------</span></span>
<span class="line"><span></span></span>
<span class="line"><span>  Orbital      Energy [Eh]      Energy [eV]      Occupancy</span></span>
<span class="line"><span>  ───────────────────────────────────────────────────────</span></span>
<span class="line"><span>     1         -20.241762        -550.8064        2.0 </span></span>
<span class="line"><span>     2          -1.268361         -34.5139        2.0 </span></span>
<span class="line"><span>     3          -0.617863         -16.8129        2.0 </span></span>
<span class="line"><span>     4          -0.452999         -12.3267        2.0 </span></span>
<span class="line"><span>     5          -0.391243         -10.6463        2.0  (HOMO)</span></span>
<span class="line"><span>     6           0.605576          16.4786        0.0  (LUMO)</span></span>
<span class="line"><span>     7           0.742245          20.1975        0.0 </span></span>
<span class="line"><span></span></span>
<span class="line"><span></span></span>
<span class="line"><span>POPULATION ANALYSIS (Atomic Charges)</span></span>
<span class="line"><span>------------------------------------</span></span>
<span class="line"><span></span></span>
<span class="line"><span>  Atom         Mulliken Charge       Löwdin Charge</span></span>
<span class="line"><span>  ──────────────────────────────────────────────────</span></span>
<span class="line"><span>   1 O             -0.366239             -0.253314</span></span>
<span class="line"><span>   2 H              0.183119              0.126657</span></span>
<span class="line"><span>   3 H              0.183119              0.126657</span></span>
<span class="line"><span></span></span>
<span class="line"><span></span></span>
<span class="line"><span>DIPOLE MOMENT</span></span>
<span class="line"><span>-------------</span></span>
<span class="line"><span></span></span>
<span class="line"><span>  X:     0.000000 au</span></span>
<span class="line"><span>  Y:     0.000000 au</span></span>
<span class="line"><span>  Z:    -0.678943 au</span></span>
<span class="line"><span>  Total:     0.678943 au    (1.7257 Debye)</span></span>
<span class="line"><span></span></span>
<span class="line"><span>  Worker threads: 1</span></span></code></pre></div>`,4)])])}const d=n(l,[["render",e]]);export{o as __pageData,d as default};
