//! Counting features in protgraph's edge qualifier strings (`QU`).
//!
//! protgraph writes the qualifiers of an edge as features joined by `&`
//! (`pep_fasta._map_qualifier_to_string`). A feature is `TYPE[...]`; an `OR` of
//! alternatives is `OR[alt|alt|...]`, each alternative being features joined by `,`
//! (alternatives may hold `OR`s themselves). Feature texts contain `,` (and maybe `|`) at
//! a deeper bracket level, so separators only count at the current level.
//!
//! Counts follow protgraph's `_count_feature(.., or_count=min)`, as for `VC`: every
//! matching feature counts 1, an `OR` the smallest count of its alternatives.

/// Feature type of a variable modification (protgraph `-vm`).
pub const VARMOD: &[u8] = b"VARMOD";

/// Number of `VARMOD` features in the qualifier string `qu`.
pub fn count_varmods(qu: &[u8]) -> u32 {
    // most edges carry no modification: skip the parse
    if !qu
        .windows(VARMOD.len() + 1)
        .any(|w| w.starts_with(VARMOD) && w[VARMOD.len()] == b'[')
    {
        return 0;
    }
    count_list(qu, b'&', VARMOD)
}

/// Feature types whose location is the reference position of the residues they put on a
/// variant node (protgraph sets no position `PO` on such nodes).
const LOCATED: [&[u8]; 3] = [b"VARIANT", b"MUTAGEN", b"CONFLICT"];

/// Start (1-based) of the first top-level `VARIANT`, `MUTAGEN` or `CONFLICT` feature of
/// `qu` (`TYPE[start:end,...]`); `None` if there is none or its start is unknown (`?`).
/// Features inside an `OR` are skipped: which alternative applies is not known.
pub fn first_location(qu: &[u8]) -> Option<u32> {
    split_top(qu, b'&').find_map(|f| {
        let open = f.iter().position(|&b| b == b'[')?;
        if !LOCATED.contains(&&f[..open]) {
            return None;
        }
        let rest = &f[open + 1..];
        let end = rest.iter().position(|&b| b == b':' || b == b',')?;
        std::str::from_utf8(&rest[..end]).ok()?.parse().ok()
    })
}

/// Sum over the features of `s`, separated by `sep` at bracket level 0.
fn count_list(s: &[u8], sep: u8, ty: &[u8]) -> u32 {
    split_top(s, sep).map(|f| count_feature(f, ty)).sum()
}

fn count_feature(f: &[u8], ty: &[u8]) -> u32 {
    let Some(open) = f.iter().position(|&b| b == b'[') else {
        return 0;
    };
    let name = &f[..open];
    if name == b"OR" {
        let inner = f[open + 1..].strip_suffix(b"]").unwrap_or(&f[open + 1..]);
        split_top(inner, b'|')
            .map(|alt| count_list(alt, b',', ty))
            .min()
            .unwrap_or(0)
    } else {
        (name == ty) as u32
    }
}

/// Splits `s` at every `sep` outside brackets. Unbalanced brackets are tolerated.
fn split_top(s: &[u8], sep: u8) -> impl Iterator<Item = &[u8]> {
    let mut depth = 0usize;
    s.split(move |&b| {
        match b {
            b'[' => depth += 1,
            b']' => depth = depth.saturating_sub(1),
            _ => {}
        }
        b == sep && depth == 0
    })
}
