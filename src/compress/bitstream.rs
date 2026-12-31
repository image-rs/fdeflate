//! Methods for encoding the deflate bitstream.

use std::{
    collections::BinaryHeap,
    io::{self, Write},
};

use crate::{
    compress::BitWriter,
    tables::{
        BITMASKS, CLCL_ORDER, DIST_SYM_TO_DIST_BASE, DIST_SYM_TO_DIST_EXTRA, FIXED_CODE_LENGTHS,
        FIXED_DIST_CODES, FIXED_LITLEN_CODES, LENGTH_TO_LEN_EXTRA, LENGTH_TO_SYMBOL,
    },
};

/// The distance symbol for a distance of 1 to 32768.
///
/// Above a distance of 2, the symbol is twice the position of the leading bit of `distance - 1`,
/// plus the bit below it.
#[inline(always)]
pub(crate) fn distance_to_dist_sym(distance: u16) -> u8 {
    debug_assert!((1..=32768).contains(&distance));

    let d = u32::from(distance) - 1;
    if d < 2 {
        return d as u8;
    }
    let log2 = d.ilog2();
    (2 * log2 + ((d >> (log2 - 1)) & 1)) as u8
}

pub(crate) enum Symbol {
    LiteralRun {
        start: u32,
        end: u32,
    },
    Backref {
        length: u16,
        distance: u16,
        dist_sym: u8,
    },
}

pub(crate) fn write_block<W: Write>(
    writer: &mut BitWriter<W>,
    data: &[u8],
    base_index: u32,
    symbols: &[Symbol],
    eof: bool,
) -> io::Result<()> {
    let mut frequencies = [0u32; 286];
    let mut dist_frequencies = [0u32; 30];
    frequencies[256] = 1;

    let mut f2 = [0u32; 256];
    let mut f3 = [0u32; 256];
    let mut f4 = [0u32; 256];

    for symbol in symbols {
        match symbol {
            Symbol::LiteralRun { start, end } => {
                let mut chunks = data[(*start - base_index) as usize..(*end - base_index) as usize]
                    .chunks_exact(4);
                for chunk in &mut chunks {
                    frequencies[chunk[0] as usize] += 1;
                    f2[chunk[1] as usize] += 1;
                    f3[chunk[2] as usize] += 1;
                    f4[chunk[3] as usize] += 1;
                }
                for &lit in chunks.remainder() {
                    frequencies[lit as usize] += 1;
                }
            }
            Symbol::Backref {
                length, dist_sym, ..
            } => {
                let sym = LENGTH_TO_SYMBOL[*length as usize - 3] as usize;
                frequencies[sym] += 1;
                dist_frequencies[*dist_sym as usize] += 1;
            }
        }
    }

    for i in 0..256 {
        frequencies[i] += f2[i] + f3[i] + f4[i];
    }

    let mut lengths = [0u8; 286];
    let mut codes = [0u16; 286];
    build_huffman_tree(&frequencies, &mut lengths, &mut codes, 15);

    let mut dist_lengths = [0u8; 30];
    let mut dist_codes = [0u16; 30];
    build_huffman_tree(&dist_frequencies, &mut dist_lengths, &mut dist_codes, 15);

    let mut num_litlen_codes = 286;
    while num_litlen_codes > 257 && lengths[num_litlen_codes - 1] == 0 {
        num_litlen_codes -= 1;
    }

    let mut num_dist_codes = 30;
    while num_dist_codes > 1 && dist_lengths[num_dist_codes - 1] == 0 {
        num_dist_codes -= 1;
    }

    let mut code_length_frequencies = [0u32; 19];
    for &length in &lengths[..num_litlen_codes] {
        code_length_frequencies[length as usize] += 1;
    }
    for &length in &dist_lengths[..num_dist_codes] {
        code_length_frequencies[length as usize] += 1;
    }
    let mut code_length_lengths = [0u8; 19];
    let mut code_length_codes = [0u16; 19];
    build_huffman_tree(
        &code_length_frequencies,
        &mut code_length_lengths,
        &mut code_length_codes,
        7,
    );

    // If the input is small, then check whether an uncompressed block or a
    // fixed code block would be cheaper.
    let mut use_fixed_block = false;
    if data.len() < 1024 {
        let stored_cost = (4 + data.len() as u32) * 8;
        let mut dynamic_cost = 14 + 19 * 3;
        let mut fixed_cost = 0;

        for &length in lengths[..num_litlen_codes]
            .iter()
            .chain(&dist_lengths[..num_dist_codes])
        {
            dynamic_cost += code_length_lengths[length as usize] as u32;
        }

        for symbol in symbols {
            match symbol {
                Symbol::LiteralRun { start, end } => {
                    for &lit in &data[(*start - base_index) as usize..(*end - base_index) as usize]
                    {
                        dynamic_cost += lengths[lit as usize] as u32;
                        fixed_cost += FIXED_CODE_LENGTHS[lit as usize] as u32;
                    }
                }
                Symbol::Backref {
                    length, dist_sym, ..
                } => {
                    let sym = LENGTH_TO_SYMBOL[*length as usize - 3] as usize;
                    let extra_bits = LENGTH_TO_LEN_EXTRA[*length as usize - 3] as u32
                        + DIST_SYM_TO_DIST_EXTRA[*dist_sym as usize] as u32;

                    dynamic_cost +=
                        lengths[sym] as u32 + dist_lengths[*dist_sym as usize] as u32 + extra_bits;
                    fixed_cost += FIXED_CODE_LENGTHS[sym] as u32 + 5 + extra_bits;
                }
            }
        }

        dynamic_cost += lengths[256] as u32;
        fixed_cost += FIXED_CODE_LENGTHS[256] as u32;

        if stored_cost < dynamic_cost && stored_cost < fixed_cost {
            if eof {
                writer.write_bits(1, 3)?;
            } else {
                writer.write_bits(0, 3)?;
            }

            let writter_inner = writer.flush()?;
            writter_inner.write_all(&(data.len() as u16).to_le_bytes())?;
            writter_inner.write_all(&(!(data.len() as u16)).to_le_bytes())?;
            writter_inner.write_all(data)?;
            return Ok(());
        } else if fixed_cost < dynamic_cost {
            use_fixed_block = true;
        }
    }

    if use_fixed_block {
        if eof {
            writer.write_bits(0b11, 3)?;
        } else {
            writer.write_bits(0b10, 3)?;
        }

        lengths.copy_from_slice(&FIXED_CODE_LENGTHS[..286]);
        codes.copy_from_slice(&FIXED_LITLEN_CODES);
        dist_lengths.fill(5);
        dist_codes.copy_from_slice(&FIXED_DIST_CODES);
    } else {
        if eof {
            writer.write_bits(0b101, 3)?; // final block
        } else {
            writer.write_bits(0b100, 3)?; // non-final block
        }

        writer.write_bits(num_litlen_codes as u64 - 257, 5)?; // hlit
        writer.write_bits(num_dist_codes as u64 - 1, 5)?; // hdist
        writer.write_bits(15, 4)?; // hclen

        for j in 0..19 {
            writer.write_bits(code_length_lengths[CLCL_ORDER[j]] as u64, 3)?;
        }

        for &length in lengths[..num_litlen_codes]
            .iter()
            .chain(&dist_lengths[..num_dist_codes])
        {
            writer.write_bits(
                code_length_codes[length as usize] as u64,
                code_length_lengths[length as usize],
            )?;
        }
    }

    for symbol in symbols {
        match symbol {
            Symbol::LiteralRun { start, end } => {
                let mut groups = data[(*start - base_index) as usize..(*end - base_index) as usize]
                    .chunks_exact(4);
                for group in &mut groups {
                    let code0 = codes[group[0] as usize] as u64;
                    let code1 = codes[group[1] as usize] as u64;
                    let code2 = codes[group[2] as usize] as u64;
                    let code3 = codes[group[3] as usize] as u64;

                    let len0 = lengths[group[0] as usize];
                    let len1 = lengths[group[1] as usize];
                    let len2 = lengths[group[2] as usize];
                    let len3 = lengths[group[3] as usize];

                    writer.write_bits(
                        code0
                            | (code1 << len0)
                            | (code2 << (len0 + len1))
                            | (code3 << (len0 + len1 + len2)),
                        len0 + len1 + len2 + len3,
                    )?;
                }

                for &lit in groups.remainder() {
                    writer.write_bits(codes[lit as usize] as u64, lengths[lit as usize])?;
                }
            }
            Symbol::Backref {
                length,
                distance,
                dist_sym,
            } => {
                let sym = LENGTH_TO_SYMBOL[*length as usize - 3] as usize;
                let len_extra = LENGTH_TO_LEN_EXTRA[*length as usize - 3];
                let dist_sym = *dist_sym as usize;

                // The whole backref is at most 15 + 5 + 15 + 13 = 48 bits, so write it in one go.
                let mut bits = codes[sym] as u64;
                let mut nbits = lengths[sym];
                bits |= ((*length as u64 - 3) & BITMASKS[len_extra as usize] as u64) << nbits;
                nbits += len_extra;
                bits |= (dist_codes[dist_sym] as u64) << nbits;
                nbits += dist_lengths[dist_sym];
                bits |= ((*distance - DIST_SYM_TO_DIST_BASE[dist_sym]) as u64) << nbits;
                nbits += DIST_SYM_TO_DIST_EXTRA[dist_sym];
                writer.write_bits(bits, nbits)?;
            }
        }
    }
    writer.write_bits(codes[256] as u64, lengths[256])?;
    Ok(())
}

fn build_huffman_tree(
    frequencies: &[u32],
    lengths: &mut [u8],
    codes: &mut [u16],
    length_limit: u8,
) -> bool {
    assert_eq!(frequencies.len(), lengths.len());
    assert_eq!(frequencies.len(), codes.len());

    if frequencies.iter().filter(|&&f| f > 0).count() <= 1 {
        lengths.fill(0);
        codes.fill(0);
        if let Some(i) = frequencies.iter().position(|&f| f > 0) {
            lengths[i] = 1;
        }
        return false;
    }

    #[derive(Eq, PartialEq, Copy, Clone, Debug)]
    struct Item(u32, u16);
    impl Ord for Item {
        fn cmp(&self, other: &Self) -> std::cmp::Ordering {
            other.0.cmp(&self.0)
        }
    }
    impl PartialOrd for Item {
        fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
            Some(self.cmp(other))
        }
    }

    // Build a huffman tree
    let mut internal_nodes = Vec::new();
    let mut nodes = BinaryHeap::from_iter(
        frequencies
            .iter()
            .enumerate()
            .filter(|(_, &frequency)| frequency > 0)
            .map(|(i, &frequency)| Item(frequency, i as u16)),
    );
    while nodes.len() > 1 {
        let Item(frequency1, index1) = nodes.pop().unwrap();
        let mut root = nodes.peek_mut().unwrap();
        internal_nodes.push((index1, root.1));
        *root = Item(
            frequency1 + root.0,
            internal_nodes.len() as u16 + frequencies.len() as u16 - 1,
        );
    }

    // Walk the tree to assign code lengths
    lengths.fill(0);
    let mut stack = Vec::new();
    stack.push((nodes.pop().unwrap().1, 0));
    while let Some((node, depth)) = stack.pop() {
        let node = node as usize;
        if node < frequencies.len() {
            lengths[node] = depth as u8;
        } else {
            let (left, right) = internal_nodes[node - frequencies.len()];
            stack.push((left, depth + 1));
            stack.push((right, depth + 1));
        }
    }

    // Limit the codes to length length_limit
    let mut max_length = 0;
    for &length in lengths.iter() {
        max_length = max_length.max(length);
    }
    if max_length > length_limit {
        let mut counts = [0u32; 16];
        for &length in lengths.iter() {
            counts[length.min(length_limit) as usize] += 1;
        }

        let mut total = 0;
        for (i, count) in counts
            .iter()
            .enumerate()
            .skip(1)
            .take(length_limit as usize)
        {
            total += count << (length_limit as usize - i);
        }

        while total > 1u32 << length_limit {
            let mut i = length_limit as usize - 1;
            while counts[i] == 0 {
                i -= 1;
            }
            counts[i] -= 1;
            counts[length_limit as usize] -= 1;
            counts[i + 1] += 2;
            total -= 1;
        }

        // assign new lengths
        let mut len = length_limit;
        let mut indexes = frequencies.iter().copied().enumerate().collect::<Vec<_>>();
        indexes.sort_unstable_by_key(|&(_, frequency)| frequency);
        for &(i, frequency) in indexes.iter() {
            if frequency > 0 {
                while counts[len as usize] == 0 {
                    len -= 1;
                }
                lengths[i] = len;
                counts[len as usize] -= 1;
            }
        }
    }

    // Assign codes
    codes.fill(0);
    let mut code = 0u32;
    for len in 1..=length_limit {
        for (i, &length) in lengths.iter().enumerate() {
            if length == len {
                codes[i] = (code as u16).reverse_bits() >> (16 - len);
                code += 1;
            }
        }
        code <<= 1;
    }
    assert_eq!(code, 2 << length_limit);

    true
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_distance_symbol() {
        for distance in 1..=32768u16 {
            let sym = distance_to_dist_sym(distance) as usize;
            let offset = distance - DIST_SYM_TO_DIST_BASE[sym];
            assert!(u32::from(offset) < 1 << DIST_SYM_TO_DIST_EXTRA[sym]);
        }
    }
}
