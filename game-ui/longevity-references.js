// Bibliography from longevity_studies.py (LONGEVITY_STUDIES), limited to citation, PMID and DOI.
window.createLongevityReferences = () => {
  const citations = [
    ["Flachsbart et al., Experimental Gerontology (2006)",16257164,"10.1016/j.exger.2005.09.008"],
    ["Herranz et al., Nature Communications (2010)",20975665,"10.1038/ncomms1001"],
    ["Satoh et al., Cell Metabolism (2013)",24011076,"10.1016/j.cmet.2013.07.013"],
    ["Mercken et al., Aging Cell (2014)",23941528,"10.1111/acel.12151"],
    ["Mitchell et al., Cell Reports (2014)",24582957,"10.1016/j.celrep.2014.01.031"],
    ["Harrison et al., Nature (2009)",19587680,"10.1038/nature08221"],
    ["Wu et al., Cell Reports (2013)",23994476,"10.1016/j.celrep.2013.07.030"],
    ["Miller et al., Aging Cell (2014)",24341993,"10.1111/acel.12194"],
    ["Mannick et al., The Lancet Healthy Longevity (2021)",33977284,"10.1016/S2666-7568(21)00062-3"],
    ["Ortega-Molina et al., Nature Aging (2024)",38849535,"10.1038/s43587-024-00635-x"],
    ["Apfeld et al., Genes & Development (2004)",15574588,"10.1101/gad.1255404"],
    ["Greer et al., Current Biology (2007)",17900900,"10.1016/j.cub.2007.08.047"],
    ["Mair et al., Nature (2011)",21331044,"10.1038/nature09706"],
    ["Stenesen et al., Cell Metabolism (2013)",23312286,"10.1016/j.cmet.2012.12.006"],
    ["Ulgherait et al., Cell Reports (2014)",25199830,"10.1016/j.celrep.2014.08.006"],
    ["Rallis et al., Scientific Reports (2017)",28281664,"10.1038/srep44257"],
    ["Weir et al., Cell Metabolism (2017)",29107506,"10.1016/j.cmet.2017.09.024"],
    ["Dos Santos et al., Aging Cell (2026)",42810392,"10.1111/acel.70721"],
    ["Qiao et al., Proteomics (2026)",42445996,"10.1002/pmic.70162"],
    ["van der Veer et al., Journal of Biological Chemistry (2007)",17307730,"10.1074/jbc.C700018200"],
    ["Stein & Imai, The EMBO Journal (2014)",24811750,"10.1002/embj.201386917"],
    ["Frederick et al., Cell Metabolism (2016)",27508874,"10.1016/j.cmet.2016.07.005"],
    ["Yoshida et al., Cell Metabolism (2019)",31204283,"10.1016/j.cmet.2019.05.015"],
    ["Chubanava et al., Cell Metabolism (2025)",40311622,"10.1016/j.cmet.2025.04.002"],
    ["Willcox et al., PNAS (2008)",18765803,"10.1073/pnas.0801030105"],
    ["Flachsbart et al., PNAS (2009)",19196970,"10.1073/pnas.0809594106"],
    ["Viviani Anselmi et al., Rejuvenation Research (2009)",19415983,"10.1089/rej.2008.0827"],
    ["Li et al., Human Molecular Genetics (2009)",19793722,"10.1093/hmg/ddp459"],
    ["Willcox et al., Aging Cell (2016)",27071935,"10.1111/acel.12452"],
    ["Flachsbart et al., Nature Communications (2017)",29234056,"10.1038/s41467-017-02183-y"],
    ["Grossi et al., Nucleic Acids Research (2018)",29733381,"10.1093/nar/gky331"],
    ["Tomás-Loba et al., Cell (2008)",19013273,"10.1016/j.cell.2008.09.034"],
    ["Atzmon et al., PNAS (2010)",19915151,"10.1073/pnas.0906191106"],
    ["Jaskelioff et al., Nature (2011)",21113150,"10.1038/nature09603"],
    ["Soerensen et al., Aging Cell (2012)",22136229,"10.1111/j.1474-9726.2011.00775.x"],
    ["Bernardes de Jesus et al., EMBO Molecular Medicine (2012)",22585399,"10.1002/emmm.201200245"],
    ["Mostoslavsky et al., Cell (2006)",16439206,"10.1016/j.cell.2005.11.044"],
    ["Kanfi et al., Nature (2012)",22367546,"10.1038/nature10815"],
    ["Tian et al., Cell (2019)",31002797,"10.1016/j.cell.2019.03.043"],
    ["Roichman et al., Nature Communications (2021)",34050173,"10.1038/s41467-021-23545-7"],
    ["Taylor et al., PNAS (2022)",35091469,"10.1073/pnas.2111176119"],
    ["Simon et al., The EMBO Journal (2022)",36215696,"10.15252/embj.2021110393"],
    ["Kuro-o et al., Nature (1997)",9363890,"10.1038/36285"],
    ["Arking et al., PNAS (2002)",11792841,"10.1073/pnas.022484299"],
    ["Kurosu et al., Science (2005)",16123266,"10.1126/science.1112766"],
    ["Semba et al., Journals of Gerontology, Series A (2011)",21474560,"10.1093/gerona/glr058"],
    ["Dubal et al., Cell Reports (2014)",24813892,"10.1016/j.celrep.2014.03.076"],
    ["Roig-Soriano et al., Molecular Therapy (2025)",39988871,"10.1016/j.ymthe.2025.02.030"],
    ["Holzenberger et al., Nature (2003)",12483226,"10.1038/nature01298"],
    ["Suh et al., PNAS (2008)",18316725,"10.1073/pnas.0705467105"],
    ["Kappeler et al., PLOS Biology (2008)",18959478,"10.1371/journal.pbio.0060254"],
    ["Bokov et al., PLOS ONE (2011)",22132081,"10.1371/journal.pone.0026891"],
    ["Xu et al., Aging Cell (2014)",23898955,"10.1111/acel.12145"],
    ["Mao et al., Nature Communications (2018)",29921922,"10.1038/s41467-018-04805-5"],
    ["Schächter et al., Nature Genetics (1994)",8136829,"10.1038/ng0194-29"],
    ["Jacobsen et al., Aging Cell (2010)",20849521,"10.1111/j.1474-9726.2010.00626.x"],
    ["Joshi et al., Nature Communications (2016)",27029810,"10.1038/ncomms11174"],
    ["Sebastiani et al., Journals of Gerontology, Series A (2019)",30060062,"10.1093/gerona/gly174"],
    ["Wolters et al., PLOS ONE (2019)",31356640,"10.1371/journal.pone.0219668"],
    ["Belloy et al., JAMA Neurology (2020)",32282020,"10.1001/jamaneurol.2020.0414"],
    ["Matheu et al., Aging Cell (2009)",19239418,"10.1111/j.1474-9726.2009.00458.x"],
    ["Baker et al., Nature (2011)",22048312,"10.1038/nature10600"],
    ["Boquoi et al., Aging Cell (2015)",25481981,"10.1111/acel.12279"],
    ["Baker et al., Nature (2016)",26840489,"10.1038/nature16932"],
    ["Grosse et al., Cell Metabolism (2020)",32485135,"10.1016/j.cmet.2020.05.002"],
    ["Valdivieso et al., Aging Cell (2026)",42649478,"10.1111/acel.70693"],
    ["Ocampo et al., Cell (2016)",27984723,"10.1016/j.cell.2016.11.052"],
    ["Browder et al., Nature Aging (2022)",37118377,"10.1038/s43587-022-00183-2"],
    ["Gill et al., eLife (2022)",35390271,"10.7554/eLife.71624"],
    ["Alle et al., Aging Cell (2022)",36251933,"10.1111/acel.13714"],
    ["Lu et al., Nature (2020)",33268865,"10.1038/s41586-020-2975-4"],
    ["Cano Macip et al., Cellular Reprogramming (2024)",38381405,"10.1089/cell.2023.0072"],
    ["Sahu et al., Science Translational Medicine (2024)",39259812,"10.1126/scitranslmed.adg1777"],
    ["Blanco & Bernabeu, Aging Cell (2011)",21668763,"10.1111/j.1474-9726.2011.00727.x"],
    ["Lopez-Mejia et al., Human Molecular Genetics (2011)",21875900,"10.1093/hmg/ddr385"],
    ["Fregoso et al., Molecular Cell (2013)",23478443,"10.1016/j.molcel.2013.02.001"],
    ["Wang et al., Journal of Cachexia, Sarcopenia and Muscle (2024)",39381961,"10.1002/jcsm.13607"],
    ["Plesa et al., Nature Aging (2026)",42875585,"10.1038/s43587-026-01234-8"],
    ["Chen et al., Genes & Development (2009)",19451219,"10.1101/gad.1779509"],
    ["Wu et al., Human Molecular Genetics (2012)",22661501,"10.1093/hmg/dds210"],
    ["Yeh et al., PLOS Biology (2019)",31593566,"10.1371/journal.pbio.3000508"],
    ["Yeh et al., International Journal of Molecular Sciences (2021)",34768917,"10.3390/ijms222111487"],
    ["Yeh et al., Journal of Biomedical Science (2022)",35871686,"10.1186/s12929-022-00838-7"],
    ["Shen et al., Journal of Biomedical Science (2024)",38263133,"10.1186/s12929-024-01005-w"],
    ["Lapierre et al., Nature Communications (2013)",23925298,"10.1038/ncomms3267"],
    ["Lin et al., Nature Communications (2018)",30353013,"10.1038/s41467-018-06624-0"],
    ["Wang et al., Neurobiology of Aging (2021)",34229273,"10.1016/j.neurobiolaging.2021.06.003"],
    ["Wong et al., Aging Cell (2023)",36419219,"10.1111/acel.13741"],
    ["Matthews et al., Cell Reports (2023)",37952157,"10.1016/j.celrep.2023.113436"],
    ["Zhang et al., eLife (2012)",23066506,"10.7554/eLife.00065"],
    ["Conte et al., Journals of Gerontology, Series A (2019)",29955888,"10.1093/gerona/gly153"],
    ["Hill et al., Nature Communications (2022)",35393401,"10.1038/s41467-022-29499-8"],
    ["Handzlik et al., Aging (2024)",39302236,"10.18632/aging.206114"],
    ["Gliniak et al., Cell Metabolism (2025)",40527315,"10.1016/j.cmet.2025.05.011"],
    ["Matsumoto et al., G3 (2019)",31619459,"10.1534/g3.119.400487"],
    ["Matsumoto & Miglietta, Genome Biology and Evolution (2021)",34132809,"10.1093/gbe/evab136"],
    ["Pascual-Torner et al., PNAS (2022)",36037356,"10.1073/pnas.2118763119"],
    ["Hasegawa et al., DNA Research (2023)",36519838,"10.1093/dnares/dsac047"],
    ["Grigorenko et al., Cell (December 2026)",43166466,"10.1016/j.cell.2026.10.048"],
    ["Ai et al., Marine Biotechnology (2026)",42635858,"10.1007/s10126-026-10697-0"],
  ];
  const control = name => document.getElementById("longevity-" + name);
  const fold = window.gameLocale?.fold ?? (text => text.toLowerCase());
  const list = control("list");
  const search = control("search");
  const year = control("year");
  const sort = control("sort");
  const selectedOnly = control("selected");
  const selectShown = control("select");
  const clear = control("clear");
  const download = control("export");
  const skip = control("skip");
  const back = control("return");

  // Keep all citation links in their regular order. A fragment link would
  // change the workspace tab, so move keyboard focus directly.
  function jump(target) {
    // WebKit may otherwise leave the first line of the search box above
    // the scrolling panel after a backwards jump.
    target.focus({preventScroll: true});
    target.scrollIntoView({block: "center", inline: "nearest", behavior: "instant"});
  }
  skip.addEventListener("click", () => jump(back));
  back.addEventListener("click", () => jump(search));

  function link(label, url) {
    const anchor = document.createElement("a");
    anchor.textContent = label;
    anchor.href = url;
    anchor.target = "_blank";
    anchor.rel = "noopener noreferrer";
    return anchor;
  }

  const items = citations.map(([citation, pmid, doi]) => {
    const row = document.createElement("li");
    const label = document.createElement("label");
    const checkbox = document.createElement("input");
    checkbox.type = "checkbox";
    label.className = "check-line";
    label.append(checkbox, citation);
    const pubmed = link("PMID " + pmid, "https://pubmed.ncbi.nlm.nih.gov/" + pmid + "/");
    const journal = link("DOI " + doi, "https://doi.org/" + doi);
    row.append(label, pubmed, journal);
    return {
      citation, row, checkbox, pubmed, journal,
      year: citation.match(/\b(?:19|20)\d{2}\b/)[0],
      text: fold([citation, pubmed.textContent, journal.textContent].join(" "))
    };
  });
  const years = new Set(items.map(item => item.year));
  for (const value of [...years].sort().reverse()) year.add(new Option(value, value));

  function update() {
    const count = items.filter(item => item.checkbox.checked).length;
    if (!count) selectedOnly.checked = false;
    selectedOnly.disabled = clear.disabled = download.disabled = !count;
    const terms = fold(search.value.trim()).split(/\s+/);
    let shown = 0;
    selectShown.disabled = true;
    for (const item of items) {
      item.row.hidden = (selectedOnly.checked && !item.checkbox.checked)
        || (year.value !== "" && year.value !== item.year)
        || !terms.every(term => item.text.includes(term));
      if (!item.row.hidden) {
        shown++;
        if (!item.checkbox.checked) selectShown.disabled = false;
      }
    }
    skip.hidden = back.hidden = !shown;
    control("count").textContent = shown + " of " + items.length + " shown · " + count + " selected";
  }

  function reorder() {
    const direction = sort.value === "oldest" ? 1 : sort.value === "newest" ? -1 : 0;
    items.sort((a, b) => direction * (a.year - b.year) || a.citation.localeCompare(b.citation));
    list.replaceChildren(...items.map(item => item.row));
    list.scrollTop = 0;
  }

  search.addEventListener("input", update);
  year.addEventListener("change", update);
  sort.addEventListener("change", reorder);
  selectedOnly.addEventListener("change", update);
  list.addEventListener("change", update);
  selectShown.addEventListener("click", () => {
    for (const item of items) if (!item.row.hidden) item.checkbox.checked = true;
    update();
  });
  clear.addEventListener("click", () => {
    for (const item of items) item.checkbox.checked = false;
    update();
  });
  download.addEventListener("click", () => {
    const references = items.filter(item => item.checkbox.checked)
      .map(item => [item.citation, item.pubmed.href, item.journal.href].join("\n"));
    const file = new Blob([references.join("\n\n") + "\n"], { type: "text/plain;charset=utf-8" });
    const anchor = document.createElement("a");
    anchor.href = URL.createObjectURL(file);
    anchor.download = "longevity-bibliography.txt";
    anchor.click();
    setTimeout(() => URL.revokeObjectURL(anchor.href), 30000);
  });
  reorder();
  update();
};
