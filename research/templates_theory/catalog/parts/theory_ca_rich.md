# Grillas teóricas para transientes Ca-rich (theory_ca_rich.csv)

Búsqueda del 2026-11-13 (agente template-scout, `kind=model_grid`).

## Fuentes registradas

| source_id | SED(t) | Descarga | Modelos | Comentario |
|---|---|---|---|---|
| `polin19_subch_doubledet` | **sí**: Sedona Lnu(t,ν), 150-27241 Å, de -0.9 a 49.9 d | GitHub, sin licencia explícita | 35 (+44 curvas ugriz/UBVRI) | La mejor opción. Solo el extremo de baja masa es Ca-rich |
| `polin21_nebular_doubledet` | no: una época (150 d) | GitHub | 33 | Complementa la fase nebular |
| `dessart15_he_detonation` | sí: 46 espectros de 1.3 a 57.9 d | Zenodo, CC BY 4.0 | 1 | Detonación de capa de He. No varía parámetros |
| `pikus26_lowmass_doubledet` | sí (Sedona) | **todavía no** (repo 404) | 6 | WD de unos 0.6 Msun con capa gruesa. La más específica para Ca-rich |
| `callan25_cohe_wd_merger` | espectros de 1 a 70 d | HESMA (a pedido) | 1 | Fusión CO+He WD |
| `zenati23_heco_co_wd_carich` | curvas de luz y espectros | no encontrada | sin cifra | Fusión HeCO-CO WD |

**Conclusión para Ca-rich:** la única grilla pública con SED(t) y varios modelos es la de Polin+19
(35 modelos). Hay que **filtrar los modelos de baja masa**: el abstract de Polin+21 asocia los progenitores
"de menor masa" con espectros nebulares tipo Ca-rich, pero no da un umbral numérico. El corte
(por ejemplo, M_WD de 0.6-0.8 Msun) hay que justificarlo leyendo la sección de resultados de
Polin+21; aquí no se verificó. Los modelos de mayor masa son SN Ia. La decisión de qué modelos entran debe
quedar escrita como regla en el script. Pikus+26 será la grilla más directa cuando se publique.

## Búsquedas hechas

- arXiv API: `abs:"Ca-rich" AND abs:models AND cat:astro-ph.HE`; `abs:"calcium-rich" AND
  abs:"radiative transfer"`; `abs:"helium shell" AND abs:"thin" AND abs:"detonation" AND
  abs:spectra`; `au:Polin AND abs:detonation`.
- WebSearch: "Polin Nugent Kasen 2019 sub-Chandrasekhar double detonation model spectra light
  curves download github data" (llevó a github.com/aepolin/DoubleDetonationModels).
- GitHub API: árbol completo del repo de Polin y sus READMEs; `miranda-pikus/Subtle-Supernovae`
  (404 el 2026-11-13).
- Se bajó un .h5 de Polin2019 (8.5 MB) a un directorio temporal para ver su estructura (`Lnu`,
  `nu`, `time`, `mu`), y luego se borró.
- Zenodo API: `calcium-rich transient models`, `helium shell detonation`, `title:"calcium-rich"`,
  `title:"Ca-rich"`, `creators.name:"Dessart, Luc"`.

## Revisadas y no registradas

- **Morán-Fraile+24** (Zenodo 8354882, "Faint calcium-rich transient from a double-detonation of a
  0.6 Msun CO WD"): el registro trae solo videos de la hidrodinámica, sin espectros ni curvas.
- **Shen+21** (Zenodo 22251321, NLTE de detonaciones sub-Chandrasekhar): son modelos de SN Ia, no de
  Ca-rich.
- **Boos & Bildsten 2026** (arXiv:2611.10431): detonaciones dobles de 0.5-0.7 Msun con capa
  delgada. El paper las compara con Iax débiles (2008ha), no con Ca-rich. Tiene una semana y no
  se revisó la disponibilidad de datos. Puede servir para Iax.
- **Hasenour+26** (Zenodo 22114577, Cattails + Sedona, licencia MIT): detonaciones dobles para el
  enrojecimiento temprano de SN Ia. No es Ca-rich.
- **Moriya+17** (arXiv:1612.02882, SN ultra-stripped): el paper las relaciona con algunos Ca-rich,
  pero Zenodo 2598724 solo tiene inlists de MESA, sin curvas ni espectros.
- **Kawana+20** (arXiv:1909.10523, TDE de enana blanca de He): el abstract dice que no se parece a
  los Ca-rich.
- **Sharon & Kushnir 2022** (arXiv:2212.14290): historias de deposición gamma. No es una grilla.
- **Irani+23** (Zenodo 8364121, SN 2022oqm): código de ajuste de cuerpo negro. No es un modelo.

## Pendiente

- Vigilar el repo de Pikus+26 (GitHub y Zenodo) cuando el paper sea aceptado.
- Revisar en HESMA si los espectros de Callan+25 ya están (requiere pedir acceso).
- Pedir a Zenati/Dessart las curvas y espectros de Zenati+23.
- El repo de Polin no tiene archivo LICENSE: antes de publicar templates derivados hay que pedir
  permiso explícito o, como mínimo, citarlo según lo que pide el README.
