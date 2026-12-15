//! Similarity measures between count fingerprints.

/// Count-based Tanimoto similarity: `Σ min(a, b) / Σ max(a, b)`.
///
/// On binary fingerprints this is the classic Tanimoto similarity.
/// Returns `None` when both fingerprints are all zeros: they describe neither
/// molecule.
///
/// # Panics
/// When the fingerprints differ in length.
#[must_use]
pub fn count_tanimoto(a: &[usize], b: &[usize]) -> Option<f64> {
    assert_eq!(a.len(), b.len(), "fingerprints differ in length");
    let (overlap, union) = a.iter().zip(b).fold((0, 0), |(overlap, union), (&x, &y)| {
        (overlap + x.min(y), union + x.max(y))
    });
    (union != 0).then(|| overlap as f64 / union as f64)
}

/// Cosine similarity. Returns `None` when either fingerprint is all zeros.
///
/// # Panics
/// When the fingerprints differ in length.
#[must_use]
pub fn cosine(a: &[usize], b: &[usize]) -> Option<f64> {
    assert_eq!(a.len(), b.len(), "fingerprints differ in length");
    let (dot, norm_a, norm_b) =
        a.iter()
            .zip(b)
            .fold((0.0, 0.0, 0.0), |(dot, norm_a, norm_b), (&x, &y)| {
                let (x, y) = (x as f64, y as f64);
                (dot + x * y, norm_a + x * x, norm_b + y * y)
            });
    (norm_a != 0.0 && norm_b != 0.0).then(|| dot / (norm_a.sqrt() * norm_b.sqrt()))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn count_tanimoto_uses_counts() {
        assert_eq!(count_tanimoto(&[2, 0, 1], &[1, 3, 1]), Some(2.0 / 6.0));
        assert_eq!(count_tanimoto(&[0, 0], &[0, 0]), None);
    }

    #[test]
    fn cosine_handles_zero_vectors() {
        assert!((cosine(&[1, 1], &[2, 2]).unwrap() - 1.0).abs() < 1e-12);
        assert_eq!(cosine(&[1, 0], &[0, 1]), Some(0.0));
        assert_eq!(cosine(&[0, 0], &[1, 1]), None);
    }
}
