# eiche.g — Eichung von hgen.g gegen alle H1/H2/H4-Zeilen in daten/eichung/soll_*.csv
Read("./programme/gegen/hgen.g");

ReadSollH := function(ord, typ)
    local fn, str, lines, res, l, parts;
    fn := Concatenation("./daten/eichung/soll_", String(ord), ".csv");
    str := StringFile(fn);
    if str = fail then Error("Datei fehlt: ", fn); fi;
    lines := SplitString(str, "\n");
    res := [];
    for l in lines do
        if Length(l) = 0 then continue; fi;
        parts := SplitString(l, ";");
        if Length(parts) >= 5 and parts[2] = typ then
            Add(res, l);
        fi;
    od;
    Sort(res);
    return res;
end;

CheckCase := function(p, j, n)
    local ord, typ, t0, c, got, want, ok, totGot, totWant, i;
    ord := 2^n * p;
    typ := Concatenation("H", String(2^j));
    t0 := Runtime();
    c := EnumerateHj(p, j, n);
    got := FormatSollLines(p, j, n, c);
    Sort(got);
    want := ReadSollH(ord, typ);
    ok := (got = want);
    totGot := Sum(c, x -> x[3]);
    totWant := Sum(want, l -> Int(SplitString(l, ";")[5]));
    Print(ord, " ", typ, " (p=", p, ",n=", n, "): got=", totGot, " want=", totWant,
          " lines=", Length(got), "/", Length(want), " ok=", ok,
          " time=", Runtime() - t0, "ms\n");
    if not ok then
        Print("  --- DIFF ---\n");
        Print("  In got but not want:\n");
        for i in Difference(got, want) do Print("   + ", i, "\n"); od;
        Print("  In want but not got:\n");
        for i in Difference(want, got) do Print("   - ", i, "\n"); od;
    fi;
    return ok;
end;

allOk := true;
cases := [
    # p = 3
    [3, 0, 4], [3, 1, 4],
    [3, 0, 5], [3, 1, 5],
    [3, 0, 6], [3, 1, 6],
    # p = 5
    [5, 0, 4],
    [5, 0, 5], [5, 1, 5],
    [5, 0, 6], [5, 1, 6], [5, 2, 6],
    [5, 0, 7], [5, 1, 7], [5, 2, 7],
    # p = 7
    [7, 0, 4],
    [7, 0, 5],
    [7, 0, 6],
    [7, 0, 7], [7, 1, 7]
];
for cfg in cases do
    if not CheckCase(cfg[1], cfg[2], cfg[3]) then
        allOk := false;
    fi;
od;
Print("ALLE KLEINEN EICHUNGEN OK = ", allOk, "\n");
QuitGap(0);
