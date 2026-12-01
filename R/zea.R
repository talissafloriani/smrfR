# Artwork used by the app and the vignette.
# "Zea", the SMRF guide: an original character, a glossy blue flint maize kernel
# (broad crown, tapering to the tip cap, germ on its face).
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
    party = '<path d="M33 104 Q12 92 12 70" stroke="url(#ARM)" stroke-width="10" fill="none" stroke-linecap="round"/>
             <path d="M127 104 Q148 92 148 70" stroke="url(#ARM)" stroke-width="10" fill="none" stroke-linecap="round"/>',
    thinking = '<path d="M34 114 Q14 124 16 144" stroke="url(#ARM)" stroke-width="10" fill="none" stroke-linecap="round"/>
                <path d="M127 106 Q148 100 140 86" stroke="url(#ARM)" stroke-width="10" fill="none" stroke-linecap="round"/>',
    '<path d="M34 114 Q14 124 16 144" stroke="url(#ARM)" stroke-width="10" fill="none" stroke-linecap="round"/>
     <path d="M126 114 Q146 124 144 144" stroke="url(#ARM)" stroke-width="10" fill="none" stroke-linecap="round"/>')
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
  <!-- kernel body: a flint maize kernel, broad rounded crown tapering to the tip cap -->
  <path d="M80 24 C112 24 134 30 136 54 C138 82 130 112 116 138 C106 158 96 171 90 177 L70 177 C64 171 54 158 44 138 C30 112 22 82 24 54 C26 30 48 24 80 24 Z"
        fill="url(#%s)" stroke="#0B1B3F" stroke-width="2.4"/>
  <!-- crown (lighter, slightly flattened top) -->
  <path d="M34 46 C40 32 60 29 80 29 C100 29 120 32 126 46 C112 41 96 40 80 40 C64 40 48 41 34 46 Z" fill="#ffffff" opacity="0.16"/>
  <!-- germ (embryo) on the face of the kernel -->
  <path d="M80 106 C93 106 99 128 96 148 C93 163 87 170 80 170 C73 170 67 163 64 148 C61 128 67 106 80 106 Z" fill="url(#%s)" opacity="0.75"/>
  <path d="M80 112 C89 114 92 132 90 148 C88 160 84 164 80 165" stroke="#ffffff" stroke-width="1.4" fill="none" opacity="0.35"/>
  <!-- pericarp sheen and rim shade -->
  <path d="M130 66 C134 96 124 126 108 150" stroke="#0B1B3F" stroke-width="7" fill="none" opacity="0.16" stroke-linecap="round"/>
  <path d="M40 60 C36 84 40 108 50 128" stroke="#ffffff" stroke-width="5" fill="none" opacity="0.16" stroke-linecap="round"/>
  <ellipse cx="50" cy="50" rx="13" ry="7" fill="#ffffff" opacity="0.5" transform="rotate(-24 50 50)"/>
  <ellipse cx="64" cy="38" rx="3.6" ry="2.2" fill="#ffffff" opacity="0.8" transform="rotate(-15 64 38)"/>
  <!-- tip cap (pedicel) -->
  <path d="M70 176 Q80 193 90 176 Q80 180 70 176 Z" fill="#C9A66B" stroke="#4A2E27" stroke-width="1"/>
  <g transform="translate(0 -20)">
  %s
  %s
  <ellipse cx="44" cy="108" rx="11" ry="7" fill="url(#%s)"/>
  <ellipse cx="116" cy="108" rx="11" ry="7" fill="url(#%s)"/>
  %s
  %s
  </g>
</svg>', mood, size, round(size * 1.25),
          g("body"), g("germ"), g("leaf"), g("arm"), g("eye"), g("blush"),
          arms, g("body"), g("germ"),
          brows, eyes, g("blush"), g("blush"), mouth, sparkles)
}
