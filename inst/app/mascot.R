# "Zea", the SMRF guide: an original character, a blue maize kernel with a leaf sprout.
# mood: "happy", "thinking" (while something runs), "party" (after a result), "worried"

zea_svg <- function(mood = "happy", size = 120) {
  mouth <- switch(mood,
    thinking = '<ellipse cx="60" cy="110" rx="4" ry="5" fill="#0B2E59"/>',
    party    = '<path d="M46 104 Q60 124 74 104 Z" fill="#0B2E59"/><path d="M52 110 Q60 116 68 110" stroke="#F48FB1" stroke-width="3" fill="none"/>',
    worried  = '<path d="M49 112 Q60 104 71 112" stroke="#0B2E59" stroke-width="3" fill="none" stroke-linecap="round"/>',
               '<path d="M48 106 Q60 118 72 106" stroke="#0B2E59" stroke-width="3.2" fill="none" stroke-linecap="round"/>')
  arms <- if (mood == "party") {
    '<path d="M24 92 Q12 78 14 64" stroke="#1565C0" stroke-width="6" fill="none" stroke-linecap="round"/>
     <path d="M96 92 Q108 78 106 64" stroke="#1565C0" stroke-width="6" fill="none" stroke-linecap="round"/>'
  } else if (mood == "thinking") {
    '<path d="M24 100 Q12 104 14 114" stroke="#1565C0" stroke-width="6" fill="none" stroke-linecap="round"/>
     <path d="M96 100 Q104 92 92 84" stroke="#1565C0" stroke-width="6" fill="none" stroke-linecap="round"/>'
  } else {
    '<path d="M24 100 Q12 106 14 116" stroke="#1565C0" stroke-width="6" fill="none" stroke-linecap="round"/>
     <path d="M96 100 Q108 106 106 116" stroke="#1565C0" stroke-width="6" fill="none" stroke-linecap="round"/>'
  }
  brows <- if (mood == "worried")
    '<path d="M37 82 L51 77" stroke="#0B2E59" stroke-width="2.5" stroke-linecap="round"/><path d="M83 82 L69 77" stroke="#0B2E59" stroke-width="2.5" stroke-linecap="round"/>' else ""
  look <- if (mood == "thinking") c(2, -3) else c(1, 1)
  sprintf('
<svg class="zea zea-%s" width="%d" height="%d" viewBox="0 0 120 150" xmlns="http://www.w3.org/2000/svg" role="img" aria-label="Zea, the SMRF guide">
  <defs>
    <linearGradient id="zeaBody" x1="0" y1="0" x2="0.4" y2="1">
      <stop offset="0" stop-color="#64B5F6"/><stop offset="1" stop-color="#1565C0"/>
    </linearGradient>
  </defs>
  <path d="M60 34 Q58 22 61 10" stroke="#2E7D32" stroke-width="4" fill="none" stroke-linecap="round"/>
  <path d="M60 22 Q40 4 26 14 Q42 26 60 22 Z" fill="#43A047"/>
  <path d="M61 16 Q78 -2 96 6 Q82 22 61 16 Z" fill="#66BB6A"/>
  %s
  <path d="M60 30 C88 34 104 66 102 100 C100 128 82 144 60 144 C38 144 20 128 18 100 C16 66 32 34 60 30 Z"
        fill="url(#zeaBody)" stroke="#0B2E59" stroke-width="2.5"/>
  <ellipse cx="44" cy="58" rx="10" ry="6" fill="#ffffff" opacity="0.35" transform="rotate(-25 44 58)"/>
  <ellipse cx="46" cy="90" rx="10" ry="11" fill="#ffffff"/>
  <ellipse cx="74" cy="90" rx="10" ry="11" fill="#ffffff"/>
  <circle cx="%g" cy="%g" r="5" fill="#0B2E59"/><circle cx="%g" cy="%g" r="5" fill="#0B2E59"/>
  <circle cx="%g" cy="%g" r="1.6" fill="#ffffff"/><circle cx="%g" cy="%g" r="1.6" fill="#ffffff"/>
  %s
  <ellipse cx="34" cy="104" rx="6" ry="3.5" fill="#F48FB1" opacity="0.55"/>
  <ellipse cx="86" cy="104" rx="6" ry="3.5" fill="#F48FB1" opacity="0.55"/>
  %s
  <path d="M42 128 Q60 134 78 128" stroke="#90CAF9" stroke-width="2" fill="none" opacity="0.7"/>
</svg>', mood, size, round(size * 1.25), arms,
          46 + look[1], 90 + look[2], 74 + look[1], 90 + look[2],
          47.5 + look[1], 88 + look[2], 75.5 + look[1], 88 + look[2],
          brows, mouth)
}
