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

#[cfg(test)]
mod tests {
    use super::{count_varmods, first_location};

    #[test]
    fn first_location_of_a_located_feature() {
        let loc = |s: &str| first_location(s.as_bytes());
        assert_eq!(loc("VARIANT[69:69,V -> M, VAR_062028]"), Some(69));
        assert_eq!(loc("VARMOD[5:5,M:16]&MUTAGEN[143:144,RW->A]"), Some(143));
        assert_eq!(loc("CONFLICT[7:7,A -> C]&VARIANT[9:9,C -> D]"), Some(7));
        assert_eq!(loc("VARIANT[?:12,Missing]"), None);
        assert_eq!(loc("OR[VARIANT[1:1,A -> C]|VARIANT[2:2,A -> D]]"), None);
        assert_eq!(loc("SIGNAL[1:22]"), None);
        assert_eq!(loc(""), None);
    }

    fn count(s: &str) -> u32 {
        count_varmods(s.as_bytes())
    }

    #[test]
    fn plain_features() {
        assert_eq!(count(""), 0);
        assert_eq!(count("None"), 0);
        assert_eq!(count("VARIANT[143:143,R -> W, VAR_1]"), 0);
        assert_eq!(count("VARMOD[5:5,M:15.994915]"), 1);
        assert_eq!(
            count("VARIANT[3:3,A -> C, VAR_2]&VARMOD[5:5,M:15.994915]&VARMOD[1:1,NPEPTERM:42.0]"),
            2
        );
        // the type must match exactly
        assert_eq!(count("FIXMOD[5:5,C:57.021464]&XVARMOD[1:1,x]"), 0);
    }

    #[test]
    fn or_takes_the_smallest_alternative() {
        assert_eq!(
            count("OR[VARMOD[1:1,S:79.9],VARMOD[2:2,S:79.9]|VARMOD[3:3,T:79.9]]"),
            1
        );
        assert_eq!(
            count("OR[VARMOD[1:1,S:79.9]|VARIANT[2:2,A -> C, VAR_3]]"),
            0
        );
        assert_eq!(
            count(
                "OR[VARMOD[1:1,S:79.9],VARMOD[2:2,S:79.9]|VARMOD[3:3,T:79.9],VARMOD[4:4,T:79.9]]&VARMOD[5:5,M:16]"
            ),
            3
        );
        // an empty alternative (VAR_SEQ is not written) counts 0
        assert_eq!(count("OR[|VARMOD[1:1,M:16]]"), 0);
        // nested
        assert_eq!(
            count(
                "OR[OR[VARMOD[1:1,a]|VARMOD[2:2,b],VARMOD[3:3,c]],VARMOD[4:4,d]|VARMOD[5:5,e],VARMOD[6:6,f],VARMOD[7:7,g]]"
            ),
            2
        );
    }

    #[test]
    fn separators_inside_feature_texts_are_ignored() {
        assert_eq!(
            count("OR[VARIANT[1:1,A -> C | D, VAR_1],VARMOD[2:2,M:16]]"),
            1
        );
        assert_eq!(count("VARIANT[1:1,a&b]&VARMOD[2:2,M:16]"), 1);
    }
}
