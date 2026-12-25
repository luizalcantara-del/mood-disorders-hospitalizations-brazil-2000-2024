*==============================================================================
* Sensibilidade para a pandemia (2020-2021) - rodada 2 dos revisores
* Internacoes por transtornos de humor (CID-10 F30-F39), Brasil, 2000-2024
* Manuscrito IJERPH 4714596 (Mabelle Cesar da Costa et al.)
*
* Responde ao Revisor 1:
*   1. Joinpoint nacional e por regiao com variavel indicadora para 2020-2021
*      (Tabela Suplementar S3)
*   2. VPA 2016-2024 por regiao, sexo e faixa etaria sem 2020 e 2021
*      (indicadoras para cada ano), com valores de q de Benjamini-Hochberg
*      (Tabela Suplementar S4)
*
* Banco de entrada (nao e alterado e nao e salvo por cima):
*   banco_transtornos_humor_2000_2024.dta
*   variaveis: ano regiao sexo faixa internacoes obitos populacao
*
* Os pontos de inflexao com a indicadora foram escolhidos no script Python
* (sensibilidade_pandemia.py), por menor soma de quadrados e BIC, como na
* analise principal. Aqui o modelo final de cada serie e reajustado.
*
* Stata 16.1. Rodar com o diretorio de trabalho na pasta do banco.
*==============================================================================
version 16
clear all
set more off

use "banco_transtornos_humor_2000_2024.dta", clear

* Pesos da populacao padrao mundial da OMS (Ahmad et al., 2001), 1 a 79 anos
gen double w = .
replace w = 8.86*4/5 + 8.69 + 8.60 if faixa == "1-14"
replace w = 8.47 if faixa == "15-19"
replace w = 8.22 if faixa == "20-24"
replace w = 7.93 if faixa == "25-29"
replace w = 7.61 if faixa == "30-34"
replace w = 7.15 if faixa == "35-39"
replace w = 6.59 if faixa == "40-44"
replace w = 6.04 if faixa == "45-49"
replace w = 5.37 if faixa == "50-54"
replace w = 4.55 if faixa == "55-59"
replace w = 3.72 if faixa == "60-64"
replace w = 2.96 if faixa == "65-69"
replace w = 2.21 if faixa == "70-74"
replace w = 1.52 if faixa == "75-79"
assert w < .

tempfile base
save `base'

*------------------------------------------------------------------------------
* Programa: taxa padronizada por idade (metodo direto) por ano
*------------------------------------------------------------------------------
capture program drop asr_serie
program define asr_serie
    syntax [if], out(string)
    marksample touse
    keep if `touse'
    collapse (sum) n=`out' populacao (mean) w, by(ano faixa)
    gen double r = n/populacao*1e5
    gen double rw = r*w
    collapse (sum) rw w n populacao, by(ano)
    gen double asr   = rw/w
    gen double lasr  = log10(asr)
    tsset ano
end

*==============================================================================
* 1. Joinpoint com indicadora para 2020-2021 (ambos os sexos)
*    Cada linha: serie, primeiro ponto, segundo ponto (0 = sem ponto)
*==============================================================================
foreach spec in "Brazil 2010 2015" "North 2015 0" "Northeast 2010 2015" "Southeast 2008 2016" "South 2008 2015" "Central-West 0 0" {
    tokenize `spec'
    local r  `1'
    local k1 `2'
    local k2 `3'
    use `base', clear
    if "`r'" != "Brazil" {
        keep if regiao == "`r'"
    }
    asr_serie, out(internacoes)
    gen byte covid = inlist(ano, 2020, 2021)
    local rhs "ano"
    local seg2 "ano"
    local seg3 "ano"
    local aapc "ano"
    if `k1' > 0 {
        gen double s1 = max(ano - `k1', 0)
        local rhs  "`rhs' s1"
        local seg2 "ano + s1"
        local seg3 "ano + s1"
        local aapc "`aapc' + ((2024-`k1')/24)*s1"
    }
    if `k2' > 0 {
        gen double s2 = max(ano - `k2', 0)
        local rhs  "`rhs' s2"
        local seg3 "ano + s1 + s2"
        local aapc "`aapc' + ((2024-`k2')/24)*s2"
    }
    quietly prais lasr `rhs' covid, rhotype(regress)
    local t = invttail(e(df_r), 0.025)
    display _n as text "=== `r' (pontos: `k1', `k2'; 0 = sem ponto) ==="
    quietly lincom ano
    display as text "Segmento 1: VPA " %5.2f (10^r(estimate)-1)*100 ///
        " (" %5.2f (10^(r(estimate)-`t'*r(se))-1)*100 " a " %5.2f (10^(r(estimate)+`t'*r(se))-1)*100 ")"
    if `k1' > 0 {
        quietly lincom `seg2'
        display as text "Segmento 2: VPA " %5.2f (10^r(estimate)-1)*100 ///
            " (" %5.2f (10^(r(estimate)-`t'*r(se))-1)*100 " a " %5.2f (10^(r(estimate)+`t'*r(se))-1)*100 ")"
    }
    if `k2' > 0 {
        quietly lincom `seg3'
        display as text "Segmento 3: VPA " %5.2f (10^r(estimate)-1)*100 ///
            " (" %5.2f (10^(r(estimate)-`t'*r(se))-1)*100 " a " %5.2f (10^(r(estimate)+`t'*r(se))-1)*100 ")"
    }
    quietly lincom `aapc'
    display as text "VPMA 2000-2024: " %5.2f (10^r(estimate)-1)*100 ///
        " (" %5.2f (10^(r(estimate)-`t'*r(se))-1)*100 " a " %5.2f (10^(r(estimate)+`t'*r(se))-1)*100 ")"
    quietly lincom covid
    display as text "Nivel em 2020-2021 (%): " %6.2f (10^r(estimate)-1)*100 ///
        " (" %6.2f (10^(r(estimate)-`t'*r(se))-1)*100 " a " %6.2f (10^(r(estimate)+`t'*r(se))-1)*100 ")"
}

*==============================================================================
* 2. VPA 2016-2024 por regiao, sexo e faixa etaria sem 2020 e 2021
*    (indicadoras para 2020 e para 2021) e correcao de Benjamini-Hochberg
*==============================================================================
tempname ph
tempfile res
postfile `ph' str14 regiao str8 sexo str6 faixa double(apc lo hi p) using `res'
use `base', clear
levelsof regiao, local(regs)
levelsof faixa, local(fxs)
foreach r of local regs {
    foreach s in "Female" "Male" {
        foreach f of local fxs {
            use `base', clear
            keep if regiao == "`r'" & sexo == "`s'" & faixa == "`f'" & inrange(ano, 2016, 2024)
            gen double taxa = internacoes/populacao*1e5
            quietly count if taxa <= 0
            if r(N) > 0 {
                post `ph' ("`r'") ("`s'") ("`f'") (.) (.) (.) (.)
                continue
            }
            gen double lt = log10(taxa)
            gen byte d2020 = ano == 2020
            gen byte d2021 = ano == 2021
            tsset ano
            * Se o rho estimado sair de (-1, 1), o prais retira a primeira observacao
            * (Cochrane-Orcutt). Acontece em Central-West, Male, 40-44.
            capture quietly prais lt ano d2020 d2021, rhotype(regress)
            if _rc != 0 {
                post `ph' ("`r'") ("`s'") ("`f'") (.) (.) (.) (.)
                continue
            }
            local b  = _b[ano]
            local se = _se[ano]
            local t  = invttail(e(df_r), 0.025)
            post `ph' ("`r'") ("`s'") ("`f'") ((10^`b' - 1)*100) ((10^(`b' - `t'*`se') - 1)*100) ///
                ((10^(`b' + `t'*`se') - 1)*100) (2*ttail(e(df_r), abs(`b'/`se')))
        }
    }
}
postclose `ph'
use `res', clear
* Benjamini-Hochberg
sort p
gen m = sum(p < .)
quietly summarize m
local M = r(max)
gen double bh = p*`M'/_n if p < .
gsort -p
replace bh = min(bh, bh[_n-1]) if _n > 1 & p < .
replace bh = 1 if bh > 1 & bh < .
rename bh q
gen str6 tendencia = cond(p >= ., "-", cond(q < 0.05, cond(apc > 0, "up", "down"), "stable"))
sort regiao sexo faixa
format apc lo hi %6.2f
format p q %6.3f
list regiao sexo faixa apc lo hi q tendencia, noobs sepby(regiao sexo)
tab regiao tendencia if sexo == "Female"
tab regiao tendencia if sexo == "Male"

* Fim. Nenhum banco foi salvo ou sobrescrito.
