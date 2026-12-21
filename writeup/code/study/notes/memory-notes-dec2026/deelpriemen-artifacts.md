---
name: deelpriemen-artifacts
description: "Deelpriemen (substring explorer) and Priemmijden (avoid-the-prime game) artifacts, 2026-12-11"
metadata:
  node_type: memory
  type: project
  originSessionId: 2751c875-561e-4c0b-a365-4cc232389eb4
  modified: 2026-12-11T23:08:51.707Z
---

Two artifacts built 2026-12-11, source in session 2751c875 scratchpad (tmpfs, may be gone):
- Deelpriemen https://claude.ai/artifact/MFCQNobvi4hiMPifynNN6K — number → wall of all contiguous substrings with values in the blocks; bases 2–16; properties priem/kwadraat/kubus/Fibonacci/macht 2,3/driehoek/Lucas/faculteit/Catalan/tweelingpriem/palindroompriem/deelbaar door m; "kortste stuk" 1–3; live count of avoiders per length; 26 minimal primes (Shallit).
- Priemmijden https://claude.ai/artifact/8jk9ebieErDapAxEyZUu6n — append a digit in turn, each digit once, making a prime substring loses; full solver. Distinct-digit rule needed: in base 10 an even digit is always safe, and bases 5/7/11/13 also have infinite avoider sets.

- Afkapbare priemen https://claude.ai/artifact/MW12Tc49E6ApXwdhXXCsAn — 3D tree of right/left truncatable primes, bases 3–16 (left base 12 omitted: >60k nodes). See [[priemen-3d-artifact]].
