# What Zea says, in Portuguese and English. %s placeholders are filled with sprintf.

msgs <- list(
  step_data       = c(pt = "Dados", en = "Data"),
  step_pheno      = c(pt = "Fenótipo", en = "Phenotype"),
  step_stage1     = c(pt = "Modelo misto", en = "Mixed model"),
  step_trees      = c(pt = "Árvores", en = "Trees"),
  step_importance = c(pt = "Importância", en = "Importance"),
  step_perm       = c(pt = "Permutação", en = "Permutation"),

  title_data   = c(pt = "1. Marcadores e parentesco", en = "1. Markers and kinship"),
  title_pheno  = c(pt = "2. Fenótipo", en = "2. Phenotype"),
  title_stage1 = c(pt = "3. Estágio 1: ajuste pelo parentesco", en = "3. Stage 1: relatedness adjustment"),
  title_trees  = c(pt = "4. Estágio 2: crescer as árvores", en = "4. Stage 2: grow the trees"),
  title_imp    = c(pt = "5. Importância dos marcadores", en = "5. Marker importance"),
  title_perm   = c(pt = "6. Teste de permutação", en = "6. Permutation test"),

  tip_data = c(
    pt = "Oi, eu sou a <b>Zea</b>! Vou te guiar num piloto do SMRF. Aqui temos 300 linhagens do painel Ames de milho e 2.000 SNPs. O mapa de calor mostra o parentesco entre elas.",
    en = "Hi, I'm <b>Zea</b>! I'll guide you through a pilot SMRF run. Here are 300 lines of the Ames maize panel and 2,000 SNPs. The heat map shows how related they are."),
  tip_pheno = c(
    pt = "Use o fenótipo do artigo (2 QTNs fortes) ou simule um novo. Dica: com h2 baixo fica mais difícil achar os QTNs.",
    en = "Use the manuscript trait (2 strong QTNs) or simulate a new one. Tip: a lower h2 makes the QTNs harder to find."),
  tip_stage1 = c(
    pt = "Primeiro tiramos o efeito do parentesco com um modelo misto. As árvores vão aprender só o que sobra (os resíduos).",
    en = "First we remove relatedness with a mixed model. The trees will only learn what is left (the residuals)."),
  tip_trees = c(
    pt = "Hora de crescer a floresta! Eu cronometro cada árvore. Experimente trocar o motor rápido pelo original para ver a diferença de tempo: as árvores são idênticas.",
    en = "Time to grow the forest! I time every tree. Try the original engine against the fast one: the trees are identical, only the time changes."),
  tip_importance = c(
    pt = "Cada nó dá um ponto ao SNP que dividiu melhor. Os losangos dourados são os QTNs verdadeiros.",
    en = "Every node gives a point to the SNP that split best. Gold diamonds are the true QTNs."),
  tip_perm = c(
    pt = "Será que existe sinal de verdade? Embaralho os resíduos várias vezes e comparo com o observado.",
    en = "Is there real signal? I shuffle the residuals many times and compare with what we observed."),

  simulated = c(pt = "Novo fenótipo simulado! Os QTNs estão na tabela.",
                en = "New trait simulated! The QTNs are in the table."),
  stage1_done = c(pt = "Pronto! O parentesco explica h2 = %s da variação. Agora vamos às árvores.",
                  en = "Done! Relatedness explains h2 = %s of the variance. On to the trees."),
  stage1_high = c(pt = "Hmm, h2 = %s: o parentesco absorveu quase tudo e sobram resíduos muito pequenos. Talvez simular um traço com h2 menor?",
                  en = "Hmm, h2 = %s: relatedness absorbed almost everything, so the residuals are tiny. Maybe simulate a trait with a lower h2?"),
  trees_done = c(pt = "Cresci %s árvores em %s s (%s s por árvore). Veja a importância no passo 5!",
                 en = "I grew %s trees in %s s (%s s per tree). Check the importance in step 5!"),
  bench_done = c(pt = "Mesmas árvores, bem mais rápido! A diferença cresce com o número de SNPs.",
                 en = "Same trees, much faster! The gap grows with the number of SNPs."),
  imp_view = c(pt = "Estes são os SNPs mais importantes.", en = "These are the most important SNPs."),
  imp_found = c(pt = "Olha só: <b>%s</b>, perto de um QTN verdadeiro, está na posição %s do ranking.",
                en = "Look: <b>%s</b>, close to a true QTN, is ranked %s."),
  perm_sig = c(pt = "p = %s: a floresta prevê melhor que o acaso. Tem sinal!",
               en = "p = %s: the forest predicts better than chance. There is signal!"),
  perm_ns = c(pt = "p = %s: não deu para distinguir do acaso com essas configurações. Tente mais árvores ou mais permutações.",
              en = "p = %s: not distinguishable from chance with these settings. Try more trees or permutations.")
)

tr <- function(lang, key, ...) {
  m <- msgs[[key]]
  if (is.null(m)) return(key)
  s <- m[[lang]]
  if (length(list(...))) sprintf(s, ...) else s
}
