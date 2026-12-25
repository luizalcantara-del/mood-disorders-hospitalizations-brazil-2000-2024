*==============================================================================
* Reanalise - Internacoes e obitos hospitalares por transtornos de humor
* (CID-10 F30-F39), Brasil, 2000-2024
* Manuscrito IJERPH 4714596 (Mabelle Cesar da Costa et al.)
* Responde aos revisores: denominador por sexo, padronizacao por idade,
* serie interrompida em 2008, joinpoint, interacao ano x sexo, VPA com IC95%,
* correcao de Benjamini-Hochberg.
*
* Banco de entrada (nao e alterado e nao e salvo por cima):
*   banco_transtornos_humor_2000_2024.dta
*   variaveis: ano regiao sexo faixa internacoes obitos populacao
*   - internacoes/obitos: internacoes e obitos hospitalares, SIH/SUS por local de residencia
*     (TabNet, extraido em 14/12/2026; 2000-2007 por ano de processamento,
*      2008-2024 por ano de atendimento)
*   - populacao: Projecao da Populacao IBGE (revisao 2018, SIDRA tabela 7358)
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
*   uso: asr_serie, out(internacoes|obitos) [if]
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
    gen double crude = n/populacao*1e5
    gen double lasr  = log10(asr)
    tsset ano
end

*------------------------------------------------------------------------------
* Programa: VPA (APC) por Prais-Winsten em log10 da taxa
*------------------------------------------------------------------------------
capture program drop vpa
program define vpa, rclass
    syntax varname [if]
    quietly prais `varlist' ano `if', rhotype(regress)
    local b  = _b[ano]
    local se = _se[ano]
    local t  = invttail(e(df_r), 0.025)
    return scalar apc = (10^`b' - 1)*100
    return scalar lo  = (10^(`b' - `t'*`se') - 1)*100
    return scalar hi  = (10^(`b' + `t'*`se') - 1)*100
    return scalar p   = 2*ttail(e(df_r), abs(`b'/`se'))
    return scalar dw  = e(dw)
end

*==============================================================================
* 1. Contagens e taxas descritivas (Tabela 1)
*==============================================================================
use `base', clear
preserve
    collapse (sum) internacoes obitos, by(sexo)
    list, noobs
restore
preserve
    collapse (sum) internacoes obitos, by(regiao)
    list, noobs
restore

*==============================================================================
* 2. Serie nacional: taxa padronizada, serie interrompida (2008) e joinpoint
*==============================================================================
foreach s in "Both" "Female" "Male" {
    use `base', clear
    if "`s'" != "Both" keep if sexo == "`s'"
    asr_serie, out(internacoes)
    display _n as text "=== Internacoes - `s' ==="
    list ano crude asr, noobs sep(0)

    * Serie interrompida: mudanca de nivel e de inclinacao em 2008 (SIH/SIGTAP)
    gen t0   = ano - 2008
    gen post = ano >= 2008
    gen postt = post*t0
    quietly prais lasr t0 post postt, rhotype(regress)
    display as text "ITS - mudanca de nivel em 2008 (%): " ///
        %6.2f (10^_b[post]-1)*100 "  p = " %5.3f 2*ttail(e(df_r),abs(_b[post]/_se[post]))

    * VPA por periodo
    vpa lasr if ano <= 2007
    display as text "VPA 2000-2007: " %5.2f r(apc) " (" %5.2f r(lo) " a " %5.2f r(hi) ")"
    vpa lasr if ano >= 2008
    display as text "VPA 2008-2024: " %5.2f r(apc) " (" %5.2f r(lo) " a " %5.2f r(hi) ")"
    vpa lasr if ano >= 2009
    display as text "Sensibilidade sem 2008: " %5.2f r(apc) " (" %5.2f r(lo) " a " %5.2f r(hi) ")"
    vpa lasr if ano >= 2008 & !inlist(ano, 2020, 2021)
    display as text "Sensibilidade sem 2020-2021: " %5.2f r(apc) " (" %5.2f r(lo) " a " %5.2f r(hi) ")"
}

* Joinpoint (regressao segmentada continua, Prais-Winsten em log10).
* Pontos de inflexao escolhidos por menor soma de quadrados e BIC (ate 2 pontos,
* segmentos de no minimo 4 anos) no script Python. Aqui o modelo final e reajustado.
foreach spec in "Both 2008 2016" "Female 2008 2016" "Male 2010 2015" {
    tokenize `spec'
    local s `1'
    local k1 `2'
    local k2 `3'
    use `base', clear
    if "`s'" != "Both" keep if sexo == "`s'"
    asr_serie, out(internacoes)
    gen s1 = max(ano - `k1', 0)
    gen s2 = max(ano - `k2', 0)
    quietly prais lasr ano s1 s2, rhotype(regress)
    display _n as text "=== Joinpoint `s' (pontos: `k1', `k2') ==="
    local t = invttail(e(df_r), 0.025)
    foreach c in "ano" "ano + s1" "ano + s1 + s2" {
        quietly lincom `c'
        display as text "`c': VPA " %5.2f (10^r(estimate)-1)*100 ///
            " (" %5.2f (10^(r(estimate)-`t'*r(se))-1)*100 " a " %5.2f (10^(r(estimate)+`t'*r(se))-1)*100 ")"
    }
    * VPMA (AAPC) 2000-2024
    quietly lincom ano + ((2024-`k1')/24)*s1 + ((2024-`k2')/24)*s2
    display as text "VPMA 2000-2024: " %5.2f (10^r(estimate)-1)*100 ///
        " (" %5.2f (10^(r(estimate)-`t'*r(se))-1)*100 " a " %5.2f (10^(r(estimate)+`t'*r(se))-1)*100 ")"
}

*==============================================================================
* 3. Interacao ano x sexo: tendencia do log10 da razao feminino/masculino
*==============================================================================
use `base', clear
keep if sexo == "Female"
asr_serie, out(internacoes)
rename asr asr_f
keep ano asr_f
tempfile fem
save `fem'
use `base', clear
keep if sexo == "Male"
asr_serie, out(internacoes)
rename asr asr_m
keep ano asr_m
merge 1:1 ano using `fem', nogenerate
gen double lrr = log10(asr_f/asr_m)
tsset ano
list ano asr_f asr_m, noobs sep(0)
prais lrr ano if ano >= 2008, rhotype(regress)
display as text "Variacao anual da razao F/M (%): " %5.2f (10^_b[ano]-1)*100

*==============================================================================
* 4. Obitos hospitalares (nivel nacional e por sexo)
*==============================================================================
foreach s in "Both" "Female" "Male" {
    use `base', clear
    if "`s'" != "Both" keep if sexo == "`s'"
    asr_serie, out(obitos)
    display _n as text "=== Obitos hospitalares - `s' ==="
    list ano n asr, noobs sep(0)
    capture noisily vpa lasr if ano >= 2008
    if _rc == 0 display as text "VPA 2008-2024: " %5.2f r(apc) " (" %5.2f r(lo) " a " %5.2f r(hi) ")"
}

*==============================================================================
* 5. Estratificada: VPA 2016-2024 por regiao, sexo e faixa etaria (internacoes)
*    com correcao de Benjamini-Hochberg
*==============================================================================
tempname ph
tempfile res
postfile `ph' str14 regiao str8 sexo str6 faixa double(apc lo hi p dw) using `res'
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
                post `ph' ("`r'") ("`s'") ("`f'") (.) (.) (.) (.) (.)
                continue
            }
            gen double lt = log10(taxa)
            tsset ano
            vpa lt
            post `ph' ("`r'") ("`s'") ("`f'") (r(apc)) (r(lo)) (r(hi)) (r(p)) (r(dw))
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
