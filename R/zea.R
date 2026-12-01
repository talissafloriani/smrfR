# Artwork used by the app and the vignette.
# "Zea", the SMRF guide: an original character, a glossy blue maize kernel
# (like the kernels of blue flint corn) with a husk-leaf tuft and a curl of corn silk.
# mood: "happy", "thinking" (while something runs), "party" (after a result), "worried"

#' @noRd
zea_svg <- function(mood = "happy", size = 120) {
  id <- paste0("z", mood, svg_uid())
  g <- function(x) paste0(id, x)

  eyes_y <- if (mood == "thinking") 88 else 92
  look <- switch(mood, thinking = c(3, -3), worried = c(0, 1), c(1, 0))
  eye <- function(cx) sprintf(
    '<ellipse cx="%g" cy="%g" rx="11" ry="13" fill="url(#%s)"/>
     <ellipse cx="%g" cy="%g" rx="4.2" ry="5" fill="#ffffff"/>
     <circle cx="%g" cy="%g" r="2" fill="#ffffff" opacity="0.85"/>',
    cx + look[1], eyes_y + look[2], g("eye"),
    cx + look[1] - 3.5, eyes_y + look[2] - 5, cx + look[1] + 4, eyes_y + look[2] + 5)
  eyes <- if (mood == "party") {
    # happy closed eyes
    sprintf('<path d="M51 %1$g Q60 %2$g 69 %1$g" stroke="#0B1B3F" stroke-width="4" fill="none" stroke-linecap="round"/>
             <path d="M91 %1$g Q100 %2$g 109 %1$g" stroke="#0B1B3F" stroke-width="4" fill="none" stroke-linecap="round"/>',
            eyes_y + 2, eyes_y - 9)
  } else paste(eye(60), eye(100))

  mouth <- switch(mood,
    thinking = '<ellipse cx="82" cy="117" rx="4.5" ry="5.5" fill="#4D0E12"/>',
    party    = '<path d="M66 110 Q80 132 94 110 Z" fill="#4D0E12"/><path d="M72 120 Q80 127 88 120 Q80 116 72 120 Z" fill="#E8798F"/>',
    worried  = '<path d="M68 120 Q74 115 80 119 Q86 123 92 118" stroke="#4D0E12" stroke-width="3.2" fill="none" stroke-linecap="round"/>',
               '<path d="M69 111 Q80 123 91 111" stroke="#4D0E12" stroke-width="3.6" fill="none" stroke-linecap="round"/><path d="M76 116 Q80 120 84 116" fill="#E8798F"/>')

  brows <- switch(mood,
    worried  = '<path d="M48 72 Q56 66 68 70" stroke="#0B1B3F" stroke-width="3" fill="none" stroke-linecap="round"/><path d="M112 72 Q104 66 92 70" stroke="#0B1B3F" stroke-width="3" fill="none" stroke-linecap="round"/>
                <path d="M128 70 Q133 80 128 84 Q123 80 128 70 Z" fill="#A5BCD6" opacity="0.9"/>',
    thinking = '<path d="M50 70 Q58 65 68 68" stroke="#0B1B3F" stroke-width="3" fill="none" stroke-linecap="round"/>',
    "")

  arms <- switch(mood,
    party = '<path d="M24 112 Q6 96 8 72" stroke="url(#ARM)" stroke-width="10" fill="none" stroke-linecap="round"/>
             <path d="M136 112 Q154 96 152 72" stroke="url(#ARM)" stroke-width="10" fill="none" stroke-linecap="round"/>',
    thinking = '<path d="M24 118 Q8 128 12 146" stroke="url(#ARM)" stroke-width="10" fill="none" stroke-linecap="round"/>
                <path d="M134 112 Q150 104 140 92" stroke="url(#ARM)" stroke-width="10" fill="none" stroke-linecap="round"/>',
    '<path d="M24 116 Q8 126 12 146" stroke="url(#ARM)" stroke-width="10" fill="none" stroke-linecap="round"/>
     <path d="M136 116 Q152 126 148 146" stroke="url(#ARM)" stroke-width="10" fill="none" stroke-linecap="round"/>')
  arms <- gsub("ARM", g("arm"), arms)

  sparkles <- if (mood == "party") '
    <g fill="#F2C14E"><path d="M14 52 l3 8 8 3 -8 3 -3 8 -3 -8 -8 -3 8 -3z"/><path d="M146 40 l2.4 6 6 2.4 -6 2.4 -2.4 6 -2.4 -6 -6 -2.4 6 -2.4z"/></g>
    <circle cx="150" cy="70" r="3" fill="#C2405A"/><circle cx="8" cy="84" r="2.5" fill="#A5BCD6"/>' else ""

  sprintf('
<svg class="zea zea-%s" width="%d" height="%d" viewBox="0 0 160 200" xmlns="http://www.w3.org/2000/svg" role="img" aria-label="Zea, the SMRF guide">
  <defs>
    <radialGradient id="%s" cx="0.34" cy="0.28" r="0.85">
      <stop offset="0" stop-color="#8DB4FF"/><stop offset="0.35" stop-color="#3D6BEA"/>
      <stop offset="0.75" stop-color="#1D3AA8"/><stop offset="1" stop-color="#13265C"/>
    </radialGradient>
    <radialGradient id="%s" cx="0.5" cy="0.35" r="0.65">
      <stop offset="0" stop-color="#F5EFC6" stop-opacity="0.7"/><stop offset="1" stop-color="#A5BCD6" stop-opacity="0"/>
    </radialGradient>
    <linearGradient id="%s" x1="0" y1="0" x2="1" y2="1">
      <stop offset="0" stop-color="#7DC36B"/><stop offset="1" stop-color="#2F7D32"/>
    </linearGradient>
    <linearGradient id="%s" x1="0" y1="0" x2="0" y2="1">
      <stop offset="0" stop-color="#3D6BEA"/><stop offset="1" stop-color="#1D3AA8"/>
    </linearGradient>
    <radialGradient id="%s" cx="0.4" cy="0.35" r="0.7">
      <stop offset="0" stop-color="#2A3F7A"/><stop offset="1" stop-color="#0B1B3F"/>
    </radialGradient>
    <radialGradient id="%s" cx="0.5" cy="0.5" r="0.5">
      <stop offset="0" stop-color="#E8798F" stop-opacity="0.85"/><stop offset="1" stop-color="#E8798F" stop-opacity="0"/>
    </radialGradient>
  </defs>
  <ellipse cx="80" cy="190" rx="44" ry="6" fill="#0B1B3F" opacity="0.18"/>
  %s
  <!-- husk-leaf tuft and corn silk -->
  <path d="M80 34 Q62 6 34 10 Q52 28 80 34 Z" fill="url(#%s)"/>
  <path d="M80 34 Q60 18 40 13" stroke="#2F7D32" stroke-width="1.2" fill="none" opacity="0.6"/>
  <path d="M82 34 Q98 2 128 4 Q110 26 82 34 Z" fill="url(#%s)"/>
  <path d="M82 34 Q104 14 122 7" stroke="#2F7D32" stroke-width="1.2" fill="none" opacity="0.6"/>
  <path d="M81 32 Q76 14 86 8 Q94 4 90 -2" stroke="#E9C46A" stroke-width="2" fill="none" stroke-linecap="round"/>
  <path d="M83 32 Q88 18 98 16" stroke="#F5EFC6" stroke-width="1.6" fill="none" stroke-linecap="round"/>
  <!-- kernel body: dented crown, tapering to the tip cap -->
  <path d="M80 34 C100 24 134 30 140 62 C146 94 134 130 114 156 C102 171 92 178 80 178 C68 178 58 171 46 156 C26 130 14 94 20 62 C26 30 60 24 80 34 Z"
        fill="url(#%s)" stroke="#0B1B3F" stroke-width="2.4"/>
  <!-- germ (embryo face of the kernel) -->
  <path d="M80 136 C94 136 100 150 96 162 C93 170 87 173 80 173 C73 173 67 170 64 162 C60 150 66 136 80 136 Z" fill="url(#%s)" opacity="0.8"/>
  <path d="M66 34 Q80 42 94 34" stroke="#0B1B3F" stroke-width="2" fill="none" opacity="0.35" stroke-linecap="round"/>
  <!-- mottling, rim shade and gloss -->
  <g fill="#0B1B3F" opacity="0.12"><circle cx="40" cy="80" r="2"/><circle cx="122" cy="96" r="2.4"/><circle cx="112" cy="58" r="1.6"/><circle cx="46" cy="130" r="1.8"/></g>
  <path d="M136 70 C142 100 130 132 112 154" stroke="#0B1B3F" stroke-width="6" fill="none" opacity="0.18" stroke-linecap="round"/>
  <ellipse cx="50" cy="56" rx="15" ry="9" fill="#ffffff" opacity="0.55" transform="rotate(-28 50 56)"/>
  <ellipse cx="66" cy="44" rx="4" ry="2.6" fill="#ffffff" opacity="0.8" transform="rotate(-20 66 44)"/>
  <!-- tip cap -->
  <path d="M70 174 Q80 186 90 174 Q80 178 70 174 Z" fill="#C9A66B" stroke="#4A2E27" stroke-width="1"/>
  %s
  %s
  <ellipse cx="44" cy="108" rx="11" ry="7" fill="url(#%s)"/>
  <ellipse cx="116" cy="108" rx="11" ry="7" fill="url(#%s)"/>
  %s
  %s
</svg>', mood, size, round(size * 1.25),
          g("body"), g("germ"), g("leaf"), g("arm"), g("eye"), g("blush"),
          arms, g("leaf"), g("leaf"), g("body"), g("germ"),
          brows, eyes, g("blush"), g("blush"), mouth, sparkles)
}
