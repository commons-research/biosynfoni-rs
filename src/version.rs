//! Fingerprint versions: ordered selections of substructure keys.

use core::fmt;
use core::str::FromStr;

use crate::Error;
use crate::substructures::Substructure;

/// A fingerprint version: an ordered list of substructure keys.
///
/// Key order is detection order, which matters when overlap between
/// substructures is blocked: earlier keys claim atoms first.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub enum Version {
    /// `regular_1007`.
    Regular1007,
    /// `regular_1008`: `d_phenylC1_7` after the isoprene key.
    Regular1008,
    /// `strictphenyl_1016`: phenyl keys may not lie in fused rings.
    StrictPhenyl1016,
    /// `aa_1018`: adds standard and non-standard amino acids.
    Aa1018,
    /// `full_1103`: adds carbon rings of size 3 to 10. The default version.
    #[default]
    Full1103,
    /// `leaf`: no substructures.
    Leaf,
}

impl Version {
    /// Every version.
    pub const ALL: [Self; 6] = [
        Self::Regular1007,
        Self::Regular1008,
        Self::StrictPhenyl1016,
        Self::Aa1018,
        Self::Full1103,
        Self::Leaf,
    ];

    /// Version name as used by the original Biosynfoni package.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Regular1007 => "regular_1007",
            Self::Regular1008 => "regular_1008",
            Self::StrictPhenyl1016 => "strictphenyl_1016",
            Self::Aa1018 => "aa_1018",
            Self::Full1103 => "full_1103",
            Self::Leaf => "leaf",
        }
    }

    /// Identifiers of the substructure keys, in detection order.
    #[must_use]
    pub const fn substructure_ids(self) -> &'static [&'static str] {
        match self {
            Self::Regular1007 => REGULAR_1007,
            Self::Regular1008 => REGULAR_1008,
            Self::StrictPhenyl1016 => STRICTPHENYL_1016,
            Self::Aa1018 => AA_1018,
            Self::Full1103 => FULL_1103,
            Self::Leaf => &[],
        }
    }

    /// Substructure keys, in detection order.
    pub fn substructures(self) -> impl ExactSizeIterator<Item = &'static Substructure> {
        self.substructure_ids().iter().map(|id| {
            Substructure::by_id(id).expect("every version key is defined in SUBSTRUCTURES")
        })
    }
}

impl fmt::Display for Version {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.name())
    }
}

impl FromStr for Version {
    type Err = Error;

    /// Parses a version name; `default` (any case) selects [`Version::default`].
    fn from_str(s: &str) -> Result<Self, Self::Err> {
        if s.eq_ignore_ascii_case("default") {
            return Ok(Self::default());
        }
        Self::ALL
            .into_iter()
            .find(|version| version.name() == s)
            .ok_or_else(|| Error::UnknownVersion(s.to_owned()))
    }
}

const REGULAR_1007: &[&str] = &[
    "co_coa",
    "co_nadh",
    "co_nadph",
    "s_pyranose_C5O4",
    "s_furanose_C4O3",
    "s_openpyr_C6O6",
    "s_openfur_C5O5",
    "d_indoleC2N_12",
    "d_phenylC2N_9",
    "d_c5n_6",
    "d_c4n_5",
    "d_phenylC3_9_1007",
    "d_phenylC2_8_1007",
    "d_phenylC1_7_1007",
    "d_isoprene_5",
    "d2_acetyl_C2O1",
    "d2_methylmalonyl_C3",
    "d_ethyl_2",
    "d_methyl_1",
    "phosphate_2",
    "sulfonate_2",
    "hal_f",
    "hal_cl",
    "hal_br",
    "hal_i",
    "n_nitrate_1",
    "o_epoxy_1",
    "o_ether_1",
    "o_hydroxyl_1",
];

const REGULAR_1008: &[&str] = &[
    "co_coa",
    "co_nadh",
    "co_nadph",
    "s_pyranose_C5O4",
    "s_furanose_C4O3",
    "s_openpyr_C6O6",
    "s_openfur_C5O5",
    "d_indoleC2N_12",
    "d_phenylC2N_9",
    "d_c5n_6",
    "d_c4n_5",
    "d_phenylC3_9",
    "d_phenylC2_8",
    "d_phenylC1_7",
    "d_isoprene_5",
    "d2_acetyl_C2O1",
    "d2_methylmalonyl_C3",
    "d_ethyl_2",
    "d_methyl_1",
    "phosphate_2",
    "sulfonate_2",
    "hal_f",
    "hal_cl",
    "hal_br",
    "hal_i",
    "n_nitrate_1",
    "o_epoxy_1",
    "o_ether_1",
    "o_hydroxyl_1",
];

const STRICTPHENYL_1016: &[&str] = &[
    "co_coa",
    "co_nadh",
    "co_nadph",
    "s_openpyr_C6O6",
    "s_openfur_C5O5",
    "s_pyranose_C5O4",
    "s_furanose_C4O3",
    "d_indoleC2N_12",
    "d_phenylC2N_9",
    "d_c5n_6",
    "d_c4n_5",
    "d_phenylC3_9_strict",
    "d_phenylC2_8_strict",
    "d_phenylC1_7_strict",
    "d_isoprene_5",
    "d2_acetyl_C2O1",
    "d2_methylmalonyl_C3",
    "d_ethyl_2",
    "d_methyl_1",
    "phosphate_2",
    "sulfonate_2",
    "hal_f",
    "hal_cl",
    "hal_br",
    "hal_i",
    "n_nitrate_1",
    "o_epoxy_1",
    "o_ether_1",
    "o_hydroxyl_1",
];

const AA_1018: &[&str] = &[
    "co_coa",
    "co_nadh",
    "co_nadph",
    "allstnd_aminos",
    "nonstnd_aminos",
    "s_openpyr_C6O6",
    "s_openfur_C5O5",
    "s_pyranose_C5O4",
    "s_furanose_C4O3",
    "d_indoleC2N_12",
    "d_phenylC2N_9",
    "d_c5n_6",
    "d_c4n_5",
    "d_phenylC3_9_strict",
    "d_phenylC2_8_strict",
    "d_phenylC1_7_strict",
    "d_isoprene_5",
    "d2_acetyl_C2O1",
    "d2_methylmalonyl_C3",
    "d_ethyl_2",
    "d_methyl_1",
    "phosphate_2",
    "sulfonate_2",
    "hal_f",
    "hal_cl",
    "hal_br",
    "hal_i",
    "n_nitrate_1",
    "o_epoxy_1",
    "o_ether_1",
    "o_hydroxyl_1",
];

/// Largest coenzyme keys first, then amino acids (so their precursor building
/// blocks do not suppress them), sugars, Dewick's building blocks from many to
/// few atoms, non-carbon elements, and finally carbon rings of every size,
/// which are not pathway-specific and must not take precedence.
const FULL_1103: &[&str] = &[
    "co_coa",
    "co_nadh",
    "co_nadph",
    "allstnd_aminos",
    "nonstnd_aminos",
    "s_openpyr_C6O6",
    "s_openfur_C5O5",
    "s_pyranose_C5O4",
    "s_furanose_C4O3",
    "d_indoleC2N_12",
    "d_phenylC2N_9",
    "d_c5n_6",
    "d_c4n_5",
    "d_phenylC3_9_strict",
    "d_phenylC2_8_strict",
    "d_phenylC1_7_strict",
    "d_isoprene_5",
    "d2_acetyl_C2O1",
    "d2_methylmalonyl_C3",
    "d_ethyl_2",
    "d_methyl_1",
    "phosphate_2",
    "sulfonate_2",
    "hal_f",
    "hal_cl",
    "hal_br",
    "hal_i",
    "n_nitrate_1",
    "o_epoxy_1",
    "o_ether_1",
    "o_hydroxyl_1",
    "r_c3",
    "r_c4",
    "r_c5",
    "r_c6",
    "r_c7",
    "r_c8",
    "r_c9",
    "r_c10",
];

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_version_key_is_defined() {
        for version in Version::ALL {
            for id in version.substructure_ids() {
                assert!(Substructure::by_id(id).is_some(), "{version}: {id}");
            }
        }
    }

    #[test]
    fn parses_names_and_default() {
        for version in Version::ALL {
            assert_eq!(version.name().parse::<Version>().unwrap(), version);
        }
        assert_eq!("Default".parse::<Version>().unwrap(), Version::Full1103);
        assert!(matches!(
            "fps_full_0814".parse::<Version>(),
            Err(Error::UnknownVersion(_))
        ));
    }
}
