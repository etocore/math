import SpectralWitness.NativeCertificate

/-! A bounded, total parser for the JSON subset used by two-channel v1.
Objects retain their entries until duplicate-key rejection. Strings decode JSON
escapes before field-name comparison. Only integer tokens are parsed as JSON
numbers; all certificate arithmetic is represented by rational strings.
The semantics theorem is relative to this explicitly defined parser. It is not
a proof that this implementation recognizes every input of an external JSON RFC.
-/

namespace SpectralWitness.Native
namespace Input

inductive Value where
  | str : String → Value
  | num : String → Value
  | arr : List Value → Value
  | obj : List (String × Value) → Value
  deriving Repr

def isWS (c : Char) : Bool := c == ' ' || c == '\n' || c == '\r' || c == '\t'
def ws (s : List Char) : List Char := s.dropWhile isWS

def digit (c : Char) : Bool := '0' ≤ c && c ≤ '9'

def hex (c : Char) : Except String Nat :=
  if '0' ≤ c && c ≤ '9' then .ok (c.toNat - '0'.toNat)
  else if 'a' ≤ c && c ≤ 'f' then .ok (c.toNat - 'a'.toNat + 10)
  else if 'A' ≤ c && c ≤ 'F' then .ok (c.toNat - 'A'.toNat + 10)
  else .error "invalid unicode escape"

/-- Called after the opening quote. A separate size budget avoids partial defs. -/
def stringCore : Nat → List Char → List Char → Except String (String × List Char)
  | 0, _, _ => .error "string limit exceeded"
  | _ + 1, [], _ => .error "unterminated string"
  | _ + 1, '"' :: rest, acc => .ok (String.ofList acc.reverse, rest)
  | n + 1, '\\' :: rest, acc => do
    match rest with
    | '"' :: tail => stringCore n tail ('"' :: acc)
    | '\\' :: tail => stringCore n tail ('\\' :: acc)
    | '/' :: tail => stringCore n tail ('/' :: acc)
    | 'b' :: tail => stringCore n tail ('\x08' :: acc)
    | 'f' :: tail => stringCore n tail ('\x0c' :: acc)
    | 'n' :: tail => stringCore n tail ('\n' :: acc)
    | 'r' :: tail => stringCore n tail ('\r' :: acc)
    | 't' :: tail => stringCore n tail ('\t' :: acc)
    | 'u' :: a :: b :: c :: d :: tail =>
      let x ← hex a
      let y ← hex b
      let z ← hex c
      let w ← hex d
      let code := 4096 * x + 256 * y + 16 * z + w
      if 0xD800 ≤ code && code < 0xE000 then
        throw "surrogate escapes are not certificate identifiers or rational strings"
      stringCore n tail (Char.ofNat code :: acc)
    | _ => throw "invalid string escape"
  | n + 1, c :: rest, acc =>
    if c.toNat < 32 then .error "unescaped control character"
    else stringCore n rest (c :: acc)

mutual
  def value : Nat → List Char → Except String (Value × List Char)
    | 0, _ => .error "nesting or element limit exceeded"
    | n + 1, input => do
      match ws input with
      | '"' :: rest =>
        let (s, tail) ← stringCore 65536 rest []
        return (.str s, ws tail)
      | '[' :: rest =>
        match ws rest with
        | ']' :: tail => return (.arr [], ws tail)
        | more =>
          let (items, tail) ← arrayItems n more
          return (.arr items, tail)
      | '{' :: rest =>
        match ws rest with
        | '}' :: tail => return (.obj [], ws tail)
        | more =>
          let (items, tail) ← objectItems n more
          return (.obj items, tail)
      | more =>
        let token := more.takeWhile (fun c => digit c || c == '-')
        if token.isEmpty then throw "expected string, array, object, or integer"
        return (.num (String.ofList token), ws (more.drop token.length))

  def arrayItems : Nat → List Char → Except String (List Value × List Char)
    | 0, _ => .error "array limit exceeded"
    | n + 1, input => do
      let (item, rest) ← value n input
      match ws rest with
      | ']' :: tail => return ([item], ws tail)
      | ',' :: tail =>
        let (items, final) ← arrayItems n (ws tail)
        return (item :: items, final)
      | _ => throw "expected comma or closing bracket"

  def objectItems : Nat → List Char → Except String (List (String × Value) × List Char)
    | 0, _ => .error "object limit exceeded"
    | n + 1, input => do
      let (key, rest) ← match ws input with
        | '"' :: tail => stringCore 65536 tail []
        | _ => throw "expected quoted field name"
      let rest ← match ws rest with
        | ':' :: tail => pure (ws tail)
        | _ => throw "expected colon"
      let (item, rest) ← value n rest
      match ws rest with
      | '}' :: tail => return ([(key, item)], ws tail)
      | ',' :: tail =>
        let (items, final) ← objectItems n (ws tail)
        if items.any (fun kv => kv.1 == key) then throw "duplicate field"
        return ((key, item) :: items, final)
      | _ => throw "expected comma or closing brace"
end

def natural (s : List Char) : Except String Nat := do
  if s.isEmpty || !(s.all digit) then throw "expected decimal digits"
  if s.length > 1 && s.head? == some '0' then throw "leading zero"
  return s.foldl (fun a c => 10 * a + c.toNat - '0'.toNat) 0

def rationalString (s : String) : Except String ℚ := do
  let chars := s.toList
  if chars.length > 1024 then throw "rational string too long"
  let (negative, chars) := match chars with
    | '-' :: tail => (true, tail)
    | other => (false, other)
  let numChars := chars.takeWhile digit
  let n ← natural numChars
  let d ← match chars.drop numChars.length with
    | [] => pure 1
    | '/' :: tail => natural tail
    | _ => throw "invalid rational literal"
  if d == 0 then throw "zero denominator"
  let sign : ℚ := if negative then -1 else 1
  return sign * (n : ℚ) / (d : ℚ)

def rat : Value → Except String ℚ
  | .str s => rationalString s
  | _ => .error "rational fields must be strings"

def pair : Value → Except String (ℚ × ℚ)
  | .arr [a, b] => return (← rat a, ← rat b)
  | _ => .error "expected two entries"

def sym2 : Value → Except String RatSymmetric2
  | .arr [a, b] => do
    let (xx, xy) ← pair a
    let (yx, yy) ← pair b
    if xy != yx then throw "asymmetric coefficient matrix"
    return ⟨xx, xy, yy⟩
  | _ => .error "native checker requires two-channel matrices"

def field (items : List (String × Value)) (key : String) : Except String Value :=
  match items.find? (fun p => p.1 == key) with
  | some (_, v) => .ok v
  | none => .error ("missing field: " ++ key)

def fields : List String := ["schema", "assumed_state_count", "xmax",
  "observed_coefficients", "coefficient_error_budgets", "compression_basis",
  "metric_lower_bound", "discriminant_sqrt_interval", "spectrum_intervals"]

/-- Decode the complete typed contract; no missing measurement is replaced by zero. -/
def decode (v : Value) : Except String CertificateV1 := do
  let items ← match v with
    | .obj items => pure items
    | _ => throw "expected root object"
  if items.length != fields.length || items.any (fun p => !(fields.contains p.1)) then
    throw "missing or unknown fields"
  match ← field items "schema" with
  | .str "spectral-witness/two-state@1" => pure ()
  | _ => throw "unsupported schema"
  match ← field items "assumed_state_count" with
  | .num "2" => pure ()
  | _ => throw "expected integer state count 2"
  let (o0, o1, o2, o3) ← match ← field items "observed_coefficients" with
    | .arr [a, b, c, d] => pure (← sym2 a, ← sym2 b, ← sym2 c, ← sym2 d)
    | _ => throw "expected four coefficient matrices"
  let (e0, e1, e2, e3) ← match ← field items "coefficient_error_budgets" with
    | .arr [a, b, c, d] => pure (← rat a, ← rat b, ← rat c, ← rat d)
    | _ => throw "expected four error budgets"
  let (p, q) ← match ← field items "compression_basis" with
    | .arr [a, b, c, d] => do
      let (a0, a1) ← pair a
      let (b0, b1) ← pair b
      let (c0, c1) ← pair c
      let (d0, d1) ← pair d
      pure ((⟨⟨a0, b0⟩, ⟨c0, d0⟩⟩ : RatLiftedVec),
        (⟨⟨a1, b1⟩, ⟨c1, d1⟩⟩ : RatLiftedVec))
    | _ => throw "expected four-by-two compression basis"
  let (lo, hi) ← pair (← field items "discriminant_sqrt_interval")
  let (ll, lh, rl, rh) ← match ← field items "spectrum_intervals" with
    | .arr [a, b] => do
      let (ll, lh) ← pair a
      let (rl, rh) ← pair b
      pure (ll, lh, rl, rh)
    | _ => throw "expected two claimed intervals"
  return {
    assumedStateCount := 2
    xmax := ← rat (← field items "xmax")
    obs0 := o0, obs1 := o1, obs2 := o2, obs3 := o3
    eps0 := e0, eps1 := e1, eps2 := e2, eps3 := e3
    basisP := p, basisQ := q
    beta := ← rat (← field items "metric_lower_bound")
    sqrtLo := lo, sqrtHi := hi
    leftLo := ll, leftHi := lh, rightLo := rl, rightHi := rh }

def parseText (s : String) : Except String CertificateV1 := do
  if s.toUTF8.size > 65536 then throw "certificate exceeds byte limit"
  let (v, rest) ← value 64 s.toList
  if !(ws rest).isEmpty then throw "trailing input"
  decode v

def parseBytes (bytes : ByteArray) : Except String CertificateV1 := do
  if bytes.size > 65536 then throw "certificate exceeds byte limit"
  let text ← match String.fromUTF8? bytes with
    | some text => pure text
    | none => throw "invalid UTF-8"
  parseText text

/-- Return the exact parsed payload only when native rational acceptance holds. -/
def acceptedBytes (bytes : ByteArray) : Except String CertificateV1 :=
  match parseBytes bytes with
  | .error message => .error message
  | .ok c => if c.check then .ok c else .error "certificate arithmetic rejected"

/-- Soundness is about the actual certificate returned by this parser/checker.
It does not silently assert compliance with an external parser specification. -/
theorem acceptedBytes_sound (bytes : ByteArray) (c : CertificateV1)
    (h : acceptedBytes bytes = .ok c)
    (x₁ x₂ : ℝ) (v₁ v₂ : ChannelVec)
    (hm : c.Compatible x₁ x₂ v₁ v₂) : c.Encloses x₁ x₂ := by
  cases hp : parseBytes bytes with
  | error e => simp [acceptedBytes, hp] at h
  | ok d =>
    by_cases hd : d.check = true
    · have hdc : d = c := by simpa [acceptedBytes, hp, hd] using h
      subst c
      exact d.check_sound hd x₁ x₂ v₁ v₂ hm
    · simp [acceptedBytes, hp, hd] at h

end Input
end SpectralWitness.Native
