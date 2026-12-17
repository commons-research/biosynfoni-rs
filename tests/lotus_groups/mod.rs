//! LOTUS 2D-connectivity groups whose members differ only in tautomer form (260413 frozen metadata).
//! `reference` is the Fingerprint of the reference implementation (normalisation off), from the CLI of
//! biosynfoni-rs 0.3.1. Counts are sparse `(position, count)` pairs of `full_1103`.

pub struct Member {
    pub inchikey: &'static str,
    pub smiles: &'static str,
    pub reference: &'static [(usize, usize)],
}

pub struct Group {
    pub name: &'static str,
    pub members: &'static [Member],
}

pub const GROUPS: &[Group] = &[
    Group {
        name: "DLESJQYHVXNXOP",
        members: &[
            Member {
                inchikey: "DLESJQYHVXNXOP-QRKLOASZSA-N",
                smiles: r#"C/C=C(\C(=O)OC)/NC(=O)C1=CSC(=N1)C2=CSC(=N2)C3=NC4=C(C=C3)C5=NC(=CS5)C(=O)NC(C(=O)N/C(=C\OC)/C6=NC(=CS6)C(=O)NC(C7=NC(=CS7)C(=O)NC(C8=NC4=CS8)C(C)(C(C)O)O)C(C)C)C(C)O"#,
                reference: &[
                    (3, 1),
                    (11, 1),
                    (16, 5),
                    (17, 15),
                    (18, 8),
                    (19, 35),
                    (20, 8),
                    (29, 1),
                    (30, 3),
                ],
            },
            Member {
                inchikey: "DLESJQYHVXNXOP-UHFFFAOYSA-N",
                smiles: r#"CC=C(C(=O)OC)N=C(C1=CSC(=N1)C2=CSC(=N2)C3=NC4=C(C=C3)C5=NC(=CS5)C(=NC(C(=NC(=COC)C6=NC(=CS6)C(=NC(C7=NC(=CS7)C(=NC(C8=NC4=CS8)C(C)(C(C)O)O)O)C(C)C)O)O)C(C)O)O)O"#,
                reference: &[
                    (11, 1),
                    (16, 5),
                    (17, 15),
                    (18, 8),
                    (19, 35),
                    (20, 8),
                    (29, 1),
                    (30, 8),
                ],
            },
        ],
    },
    Group {
        name: "JJGZGELTZPACID",
        members: &[
            Member {
                inchikey: "JJGZGELTZPACID-OTLJHNKQSA-N",
                smiles: r#"CN1[C@@H](CC2=CC=C(C=C2)OC3=CC4=CC(=C3O)C5=CC6=C(C=C5)C(=CN6)C[C@H](C(=N[C@@H](C(=N[C@H]4C(=N[C@@H](C1=O)C7=CC(=C(C(=C7)Cl)O)Cl)O)O)C8=CC(=C(C(=C8)Cl)O)Cl)O)NC(=O)C(=O)C9=CC(=C(C(=C9)Cl)O)Cl)C(=N[C@H](C1=CC=C(C=C1)O)C(=O)O)O"#,
                reference: &[
                    (9, 1),
                    (10, 4),
                    (12, 1),
                    (14, 4),
                    (15, 4),
                    (16, 33),
                    (17, 24),
                    (19, 61),
                    (20, 1),
                    (24, 6),
                    (30, 9),
                    (34, 7),
                ],
            },
            Member {
                inchikey: "JJGZGELTZPACID-OZJJKODVSA-N",
                smiles: r#"CN1[C@@H](CC2=CC=C(C=C2)OC3=CC4=CC(=C3O)C5=CC6=C(C=C5)C(=CN6)C[C@H](C(=O)N[C@@H](C(=O)N[C@H]4C(=O)N[C@@H](C1=O)C7=CC(=C(C(=C7)Cl)O)Cl)C8=CC(=C(C(=C8)Cl)O)Cl)NC(=O)C(=O)C9=CC(=C(C(=C9)Cl)O)Cl)C(=O)N[C@@H](C1=CC=C(C=C1)O)C(=O)O"#,
                reference: &[
                    (9, 1),
                    (10, 6),
                    (12, 1),
                    (14, 4),
                    (15, 4),
                    (16, 33),
                    (17, 24),
                    (19, 61),
                    (20, 1),
                    (24, 6),
                    (30, 5),
                    (34, 7),
                ],
            },
            Member {
                inchikey: "JJGZGELTZPACID-UHFFFAOYSA-N",
                smiles: r#"CN1C(CC2=CC=C(C=C2)OC3=CC4=CC(=C3O)C5=CC6=C(C=C5)C(=CN6)CC(C(=NC(C(=NC4C(=NC(C1=O)C7=CC(=C(C(=C7)Cl)O)Cl)O)O)C8=CC(=C(C(=C8)Cl)O)Cl)O)NC(=O)C(=O)C9=CC(=C(C(=C9)Cl)O)Cl)C(=NC(C1=CC=C(C=C1)O)C(=O)O)O"#,
                reference: &[
                    (9, 1),
                    (10, 4),
                    (12, 1),
                    (14, 4),
                    (15, 4),
                    (16, 33),
                    (17, 24),
                    (19, 61),
                    (20, 1),
                    (24, 6),
                    (30, 9),
                    (34, 7),
                ],
            },
            Member {
                inchikey: "JJGZGELTZPACID-XGMXZILXSA-N",
                smiles: r#"CN1[C@@H](CC2=CC=C(C=C2)OC3=CC4=CC(=C3O)C5=CC6=C(C=C5)C(=CN6)C[C@@H](C(=O)N[C@@H](C(=O)N[C@@H]4C(=O)N[C@@H](C1=O)C7=CC(=C(C(=C7)Cl)O)Cl)C8=CC(=C(C(=C8)Cl)O)Cl)NC(=O)C(=O)C9=CC(=C(C(=C9)Cl)O)Cl)C(=O)N[C@@H](C1=CC=C(C=C1)O)C(=O)O"#,
                reference: &[
                    (9, 1),
                    (10, 6),
                    (12, 1),
                    (14, 4),
                    (15, 4),
                    (16, 33),
                    (17, 24),
                    (19, 61),
                    (20, 1),
                    (24, 6),
                    (30, 5),
                    (34, 7),
                ],
            },
        ],
    },
    Group {
        name: "NVSQQGJQHRAZND",
        members: &[
            Member {
                inchikey: "NVSQQGJQHRAZND-UHFFFAOYSA-N",
                smiles: r#"CCCCCCCCCC(CC(=NC(=CC)C(=O)N1CCCC1C(=NC(C)C(=NC(C)C(=NC(C)C(=NC(C(C)C)C(=NC(C)C(=NC(=CC)C(=NC(CO)C(=NC(C(C)C)C(=NC(C(C)CC)C(=NC(=C)C(=NC(C)C(=NC(C(C)C)C(=NC(C)C(=NC(C(C)C)C(=NC(=CC)C(=NC2C(OC(=O)C(N=C(C(N=C(C(N=C(C(N=C2O)C)O)CCN)O)CO)O)C(C)CC)C)O)O)O)O)O)O)O)O)O)O)O)O)O)O)O)O)O)O"#,
                reference: &[
                    (12, 1),
                    (16, 8),
                    (17, 30),
                    (18, 30),
                    (19, 76),
                    (20, 24),
                    (27, 1),
                    (30, 24),
                ],
            },
            Member {
                inchikey: "NVSQQGJQHRAZND-VOUVGNCQSA-N",
                smiles: r#"CCCCCCCCCC(CC(=O)N/C(=C\C)/C(=O)N1CCCC1C(=O)NC(C)C(=O)NC(C)C(=O)NC(C)C(=O)NC(C(C)C)C(=O)NC(C)C(=O)N/C(=C\C)/C(=O)NC(CO)C(=O)NC(C(C)C)C(=O)NC(C(C)CC)C(=O)NC(=C)C(=O)NC(C)C(=O)NC(C(C)C)C(=O)NC(C)C(=O)NC(C(C)C)C(=O)N/C(=C\C)/C(=O)NC2C(OC(=O)C(NC(=O)C(NC(=O)C(NC(=O)C(NC2=O)C)CCN)CO)C(C)CC)C)O"#,
                reference: &[
                    (3, 15),
                    (4, 1),
                    (12, 1),
                    (16, 8),
                    (17, 30),
                    (18, 30),
                    (19, 76),
                    (20, 24),
                    (27, 1),
                    (30, 3),
                ],
            },
        ],
    },
];

/// Fingerprint (sparse) of the canonical tautomer of a group: the reference
/// Fingerprint (normalisation off) of RDKit's canonical tautomer restricted to
/// the non-aromatic transforms (amide/imidic acid, keto/enol, imine/enamine;
/// the groups have no other site). For `NVSQQGJQHRAZND` RDKit converges only
/// from the amide member (its 1,000-tautomer cap stops the imidic acid member
/// short), so this is the amide member's. Its dehydroamino acids are
/// N-acylimines in the canonical tautomer (the `special imine f` transform).
pub fn normalised(group: &str) -> &'static [(usize, usize)] {
    match group {
        "DLESJQYHVXNXOP" => &[
            (3, 1),
            (11, 1),
            (16, 5),
            (17, 15),
            (18, 8),
            (19, 35),
            (20, 8),
            (29, 1),
            (30, 3),
        ],
        "JJGZGELTZPACID" => &[
            (9, 1),
            (10, 6),
            (12, 1),
            (14, 4),
            (15, 4),
            (16, 33),
            (17, 24),
            (19, 61),
            (20, 1),
            (24, 6),
            (30, 5),
            (34, 7),
        ],
        "NVSQQGJQHRAZND" => &[
            (3, 15),
            (4, 1),
            (12, 1),
            (16, 8),
            (17, 30),
            (18, 31),
            (19, 76),
            (20, 25),
            (27, 1),
            (30, 3),
        ],
        _ => unreachable!("{group}"),
    }
}
