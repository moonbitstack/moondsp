// 1D peak detection with height, distance, prominence, and half-height width.

///|
/// Properties computed for each peak returned by `find_peaks`.
pub(all) struct PeakProps {
  heights : Array[Double]
  prominences : Array[Double]
  widths : Array[Double]
}

///|
/// Finds local maxima in `x` filtered by optional `height`, `distance`, and `prominence`.
/// Returns `(indices, props)` matching `scipy.signal.find_peaks` semantics.
pub fn find_peaks(
  x : ArrayView[Double],
  height~ : Double = -1.0e300,
  distance~ : Int32 = 1,
  prominence~ : Double = 0.0,
) -> (Array[Int32], PeakProps) {
  let n = x.length()
  let cands : Array[Int32] = []
  let mut i = 1
  while i < n - 1 {
    if x[i] > x[i - 1] && x[i] >= x[i + 1] {
      let mut right = i
      while right + 1 < n - 1 && x[right + 1] == x[i] {
        right += 1
      }
      if right + 1 < n && x[right + 1] < x[i] {
        let mid = (i + right) / 2
        if x[mid] >= height {
          cands.push(mid)
        }
        i = right + 1
        continue
      }
    }
    i += 1
  }
  // Distance suppression (highest peaks win).
  let kept : Array[Int32] = if distance <= 1 || cands.length() <= 1 {
    cands
  } else {
    let order = cands.copy()
    order.sort_by(fn(a, b) { x[b].compare(x[a]) })
    let mask = Array::make(order.length(), true)
    for a = 0; a < order.length(); a = a + 1 {
      if !mask[a] {
        continue
      }
      for b = a + 1; b < order.length(); b = b + 1 {
        if mask[b] && (order[a] - order[b]).abs() < distance {
          mask[b] = false
        }
      }
    }
    let out : Array[Int32] = []
    for a = 0; a < order.length(); a = a + 1 {
      if mask[a] {
        out.push(order[a])
      }
    }
    out.sort()
    out
  }
  // Compute prominences and half-prominence widths, filtering by `prominence`.
  let final_idx : Array[Int32] = []
  let heights : Array[Double] = []
  let prominences : Array[Double] = []
  let widths : Array[Double] = []
  for pk in kept {
    let ph = x[pk]
    let mut left_min = ph
    let mut li = pk - 1
    while li >= 0 {
      if x[li] > ph {
        break
      }
      if x[li] < left_min {
        left_min = x[li]
      }
      li -= 1
    }
    let mut right_min = ph
    let mut ri = pk + 1
    while ri < n {
      if x[ri] > ph {
        break
      }
      if x[ri] < right_min {
        right_min = x[ri]
      }
      ri += 1
    }
    let base = left_min.max(right_min)
    let prom = ph - base
    if prom < prominence {
      continue
    }
    let eval_h = ph - 0.5 * prom
    let mut wl = pk.to_double()
    let mut l_pos = pk
    while l_pos > 0 && x[l_pos] > eval_h {
      l_pos -= 1
    }
    if x[l_pos] <= eval_h && l_pos < pk {
      let denom = x[l_pos + 1] - x[l_pos]
      wl = l_pos.to_double() +
        (if denom.abs() > 1.0e-30 { (eval_h - x[l_pos]) / denom } else { 0.0 })
    }
    let mut wr = pk.to_double()
    let mut r_pos = pk
    while r_pos < n - 1 && x[r_pos] > eval_h {
      r_pos += 1
    }
    if x[r_pos] <= eval_h && r_pos > pk {
      let denom = x[r_pos - 1] - x[r_pos]
      wr = r_pos.to_double() -
        (if denom.abs() > 1.0e-30 { (eval_h - x[r_pos]) / denom } else { 0.0 })
    }
    final_idx.push(pk)
    heights.push(ph)
    prominences.push(prom)
    widths.push((wr - wl).max(0.0))
  }
  (final_idx, { heights, prominences, widths, })
}
