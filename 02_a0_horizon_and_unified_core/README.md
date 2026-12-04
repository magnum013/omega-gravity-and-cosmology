# 🌌 Core de Gravidade Unificada do Projeto $\Omega$
**Manual Soberano de Instruções, Arquitetura de Micro-Kernels & Guia de Operação para Agentes**

*Versão de Homologação: Setembro de 2026*  
*Status da Suíte Unitária: 9/9 Micro-Kernels Aprovados (100.0% PASS 🟢)*

---

## 1. Visão Geral do Projeto $\Omega$

O **Projeto $\Omega$** é uma **Teoria de Campos Covariante e Unificada de Gravidade Modificada Causal**, projetada para descrever a física gravitacional através de todas as escalas observacionais do Universo:
1. **Sistema Solar ($r < 100\text{ AU}$):** Relatividade Geral exata ($\gamma_{\text{PPN}} = 1$) via triagem *thin-shell* ($|\dot{G}/G| < 7 \times 10^{-14}\text{ yr}^{-1}$, LLR).
2. **Dinâmica Galáctica ($1\text{ kpc} < r < 100\text{ kpc}$):** Derivação variacional exata da aceleração crítica $a_{0,\Omega} = \frac{c H_0}{2\pi} = 1{,}0705 \times 10^{-10}\text{ m/s}^2$ e da Relação de Aceleração Radial (RAR / SPARC).
3. **Aglomerados de Galáxias ($r \sim 1\text{ Mpc}$):** Equilíbrio hidrostático e lentes gravitacionais (Coma, Abell 2029, Abell 2199) sem matéria escura.
4. **Cosmologia & CMB ($z \sim 0$ a $z = 1089$):** Expansão acelerada $w_{\text{eff}}(z)$, perturbações lineares $f\sigma_8(z)$ (BOSS DR12 a $0{,}015\sigma$), tensão $S_8 = 0{,}7995$ e birrefringência da radiação cósmica de fundo (Planck PR4 $\Delta\Psi = 0{,}3136^\circ$).

---

## 2. A Ação Covariante Global Unificada $S_\Omega^{\text{total}}$

A fundação teórica de todo o código repousa sobre a Ação Escalar-Tensorial 4D:

$$S_\Omega^{\text{total}} = \int d^4x \sqrt{-g} \left[ \frac{R}{16\pi G} + \mathcal{L}_{\text{cosmo}}(\sigma) + \mathcal{L}_{\text{gal}}(\chi, \Phi; \sigma) + \mathcal{L}_{\text{CS}}(\sigma, F) \right] + S_{\text{matter}}\left[\psi_m, \tilde{g}_{\mu\nu}\right]$$

### Elementos-Chave da Ação:
* **Potencial Cinético Galáctico com Dilogaritmo ($\text{Li}_2$):**
  $$\mathcal{Q}(Y) = 2 \left[ \sqrt{Y} \ln\left(e^{\sqrt{Y}} - 1\right) - \frac{Y}{2} - \text{Li}_2\left(e^{-\sqrt{Y}}\right) + \frac{\pi^2}{6} \right]$$
  onde $Y \equiv \frac{|\vec{\nabla}\chi|^2}{a_0^2(\sigma)}$ e $\nu(Y) \equiv \frac{d\mathcal{Q}}{dY} = \frac{1}{1 - e^{-\sqrt{Y}}}$.
* **Aceleração Crítica Dinâmica:**
  $$a_0(\sigma) = \frac{c\, H(\sigma)}{2\pi}$$
* **Screening Chameleon & Thin-Shell:**
  A massa efetiva $m_{\text{eff}}(\rho) \propto \rho^{3/4}$ ativa o regime *thin-shell* em planetas e estrelas ($m_{\text{crosta}} R_{\oplus} \approx 115 \gg 1$), garantindo $\mathcal{S}_{\text{thin-shell}} \approx 1{,}4 \times 10^{-7}$ e suprimindo qualquer desvio no Sistema Solar.

---

## 3. Mapa dos 9 Micro-Kernels em `core_gravidade_unificada/`

Cada arquivo nesta pasta é um **módulo independente e autocontido**, projetado para rodar isoladamente ou como parte da suíte master:

| Arquivo | Regime Físico | Descrição / Observável |
|---|---|---|
| [`01_solar_omega1_screening.py`](file:///c:/ProjetoOmega/core_gravidade_unificada/01_solar_omega1_screening.py) | **$\Omega_1$: Sistema Solar** | Triagem de campo forte e teste de Cassini. |
| [`02_gal_omega5_sparc.py`](file:///c:/ProjetoOmega/core_gravidade_unificada/02_gal_omega5_sparc.py) | **$\Omega_5$: Galáctico** | Curvas de rotação, BTFR e aceleração crítica $a_0$. |
| [`03_cluster_omega6_lensing.py`](file:///c:/ProjetoOmega/core_gravidade_unificada/03_cluster_omega6_lensing.py) | **$\Omega_6$: Aglomerados** | Equilíbrio hidrostático de Coma (Abell 1656) e lentes. |
| [`04_cosmo_omega34_cmb.py`](file:///c:/ProjetoOmega/core_gravidade_unificada/04_cosmo_omega34_cmb.py) | **$\Omega_3/\Omega_4$: Cosmologia** | Álgebra modular $\alpha_{\text{rot}}$, $w_{\text{eff}}(z)$, $f\sigma_8$, $S_8$ e CMB. |
| [`05_metric_omega7_structural.py`](file:///c:/ProjetoOmega/core_gravidade_unificada/05_metric_omega7_structural.py) | **$\Omega_7$: Estrutural** | Métrica de distância geodésica $d_\Omega$ e fidelidade $F_{\text{struct}}$. |
| [`08_acao_variacional_qumond.py`](file:///c:/ProjetoOmega/core_gravidade_unificada/08_acao_variacional_qumond.py) | **Teórico: QUMOND $\text{Li}_2$** | Verificação variacional exata de $\frac{d\mathcal{Q}}{dY} \equiv \nu(Y)$. |
| [`09_acao_global_unificada.py`](file:///c:/ProjetoOmega/core_gravidade_unificada/09_acao_global_unificada.py) | **Teórico: Ação Global** | Acoplamento dinâmico $H(z) \to a_0(z)$ e evolução para o JWST. |
| [`10_llr_gdot_cassini_ppn.py`](file:///c:/ProjetoOmega/core_gravidade_unificada/10_llr_gdot_cassini_ppn.py) | **Campo Forte / PPN** | Verificação formal de $|\dot{G}/G|_{\text{LLR}}$ e $\gamma_{\text{PPN}}$ de Cassini. |
| [`11_chameleon_screening_axion_llr.py`](file:///c:/ProjetoOmega/core_gravidade_unificada/11_chameleon_screening_axion_llr.py) | **Chameleon / Thin-Shell** | Derivação de primeiros princípios do screening no sistema Terra-Lua. |
| [`12_cmb_acoustic_peaks_sigma_condensate.py`](file:///c:/ProjetoOmega/core_gravidade_unificada/12_cmb_acoustic_peaks_sigma_condensate.py) | **CMB / Condensado** | Picos acústicos da CMB $\ell_1, \ell_2, \ell_3$ via condensado escalar $\sigma$. |
| [`13_igm_lyman_alpha_qumond_boost.py`](file:///c:/ProjetoOmega/core_gravidade_unificada/13_igm_lyman_alpha_qumond_boost.py) | **Lyman-$\alpha$ / IGM** | Média Ponderada por Massa $\bar{Y}_{\text{mass}}$, boost nos filamentos neutros ($\nu \approx 8{,}33$) e compensação da escala de Jeans do FDM. |
| [`14_camb_boltzmann_cmb_pk_lyman_alpha.py`](file:///c:/ProjetoOmega/core_gravidade_unificada/14_camb_boltzmann_cmb_pk_lyman_alpha.py) | **Solver Boltzmann CAMB** | Integração CAMB completa, Cosmological EFE ($g_H = 2\pi a_0(z) \implies \nu \to 1{,}09$ linear) e $P(k)$ em $z=3$. |
| [`15_nbody_pm_qumond_lyman_alpha.py`](file:///c:/ProjetoOmega/core_gravidade_unificada/15_nbody_pm_qumond_lyman_alpha.py) | **N-Body PM QUMOND** | Simulador N-body 3D com Poisson QUMOND não-linear, EFE e regeneração do espectro de Lyman-$\alpha$ (MIKE/HIRES). |
| [`test_efe_lyman_alpha_numerical_audit.py`](file:///c:/ProjetoOmega/core_gravidade_unificada/test_efe_lyman_alpha_numerical_audit.py) | **Auditoria EFE & $Y_{\text{mass}}$** | Auditoria numérica estrita: EFE cosmológico vs Média Ponderada por Massa ($z=3$). |
| [`test_unitario_todos_regimes.py`](file:///c:/ProjetoOmega/core_gravidade_unificada/test_unitario_todos_regimes.py) | **Suíte de Testes Master** | Executor automatizado que valida a suíte de micro-kernels. |

---

### 3.1. Subpacote de Módulos Operacionais (`modulos_operacionais/`)

Para evitar a sobrecarga na numeração dos kernels primários e fornecer ferramentas modulares reutilizáveis, as deduções e protocolos recentes foram organizados como classes funcionais no subpacote:
📂 [`modulos_operacionais/`](file:///c:/ProjetoOmega/core_gravidade_unificada/modulos_operacionais/)
* `mod_01_atiyah_singer_a4.py`: Geometria espectral de $A_4$, relação de Burnside ($12$) e índice $\text{Index}(\mathcal{D}_A) = 3$ em $T^2$.
* `mod_02_fisher_escala_infinita.py`: Cálculo de Fisher em HCNs até $10^6$ e folga $> 98{,}63\%$ contra $I^* = 4\pi^2$.
* `mod_03_cmb_lensing_conforme.py`: Picos acústicos da CMB ($\ell_1, \ell_2, \ell_3$) e *slip* conforme $\eta = \Psi/\Phi \equiv 1{,}000000$.
* `mod_04_bancada_fabry_perot_10ghz.py`: Metrologia da cavidade criogênica a 10 GHz, protocolo popperiano e empuxo nulo ($dP/dt = 0{,}00\text{ nN}$).
* `mod_05_harmonizacao_dirichlet_fisher.py`: Prova da identidade exata $\rho = \psi^2 \implies I_{\text{Fisher}} = 4E(\psi) = 4\lambda_1 = 4\pi^2$.

Consulte o [`README.md dos Módulos Operacionais`](file:///c:/ProjetoOmega/core_gravidade_unificada/modulos_operacionais/README.md) para detalhes de calibração e guia de importação.

---

## 4. Guia Rápido de Comandos para Agentes

### Como rodar a Suíte Completa de Testes Unitários:
```bash
python core_gravidade_unificada/test_unitario_todos_regimes.py
```
*(Saída esperada: 9/9 MICRO-KERNELS UNITARIOS APROVADOS [100.0%])*

### Como rodar o Motor Monolítico Unificado:
```bash
python omega_kernel_unificado_completo.py
```

### Como rodar a Pipeline Mestre Forense:
```bash
python omega_universal_pipeline_master.py
```

### Como rodar o Teste com Dados Reais Observacionais (SPARC + BOSS + Planck):
```bash
python test_predicoes_dados_reais_omega_vs_lcdm.py
```

### Como rodar o Script Autocontido das 15 Galáxias (para revisores externos):
```bash
python sparc_15_reproduce_standalone.py
```

---

## 5. Regras Soberanas de Governança de Código para Agentes

Ao editar ou expandir este repositório, qualquer agente de IA **DEVE** seguir estas 4 diretrizes inegociáveis:

1. **PROIBIDO USO DE MOCK DATA EM ALEGAÇÕES ESTATÍSTICAS:** Sempre utilize os CSVs oficiais em `data_sparc_official/` ou dados com citação de literatura aberta (ex: BOSS DR12, Planck PR4).
2. **NUNCA DEFLACIONAR INCERTEZAS OBSERVACIONAIS:** Não utilize divisores artificiais nas barras de erro dos dados para forçar ajustes.
3. **TRANSPARÊNCIA ENTRE PREDIÇÃO ($k=0$) E CALIBRAÇÃO ($k=N$):** 
   - $a_0 = c H_0 / 2\pi$ é uma predição cega de horizonte com $\Upsilon = 0{,}50$ ($k=0$).
   - O ajuste estelar $\Upsilon_{\text{disk}} \in [0{,}05; 1{,}5]$ por galáxia é uma análise com $k=N$ parâmetros. Sempre declare qual modo está ativo.
4. **ENCODING UTF-8 OBRIGATÓRIO:** Todo script Python deve iniciar com `# -*- coding: utf-8 -*-` e tratar a saída no Windows para evitar erros de encoding CP1252.
