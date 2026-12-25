# Plan: muestrear Human-GEM como hígado sano y con PKU, y entregarlo como grafo

Archivo persistente: `infant_wbm/docs/plans/2026-12-25-human-gem-sampling/README.md`. Está escrito para que una sesión nueva, sin memoria de la anterior, lo ejecute entero dentro de Herdr.

## 1. Cómo arrancar (para ti)

1. Cierra la sesión anterior.
2. En una terminal normal:
   ```bash
   herdr          # abre Herdr, o vuelve a él si ya estaba en marcha
   cd ~/repositories/Graph_Neural_Networks_and_Phenylketonuria
   claude
   ```
3. Pega este mensaje:
   > Ejecuta hasta el final el plan de `infant_wbm/docs/plans/2026-12-25-human-gem-sampling/README.md`. Autorizo usar Herdr y `herdr-job` para este plan, como excepción a mi CLAUDE.md global, con agentes y terminales en paralelo. Autorizo commit y push de cada avance en la rama `feat/infant-wbm-humangem`.

- **Salir sin parar nada:** `ctrl+b` y luego `q`, o cierra la ventana. Para volver, `herdr`.
- **Si se reinicia el equipo:** repite los pasos 2 y 3 con este otro mensaje:
  > Continúa el plan de `infant_wbm/docs/plans/2026-12-25-human-gem-sampling/README.md` desde donde lo deja `PROGRESS.md`. Autorizo usar Herdr y `herdr-job` para este plan, como excepción a mi CLAUDE.md global, y commit y push en la rama `feat/infant-wbm-humangem`.
- **Los mensajes dan el permiso de forma explícita,** porque tu configuración global tiene Herdr desactivado y encenderlo es decisión tuya.

## 2. Reglas para la sesión que ejecuta

**Al empezar:** lee este archivo entero, `PROGRESS.md` y `lanes/*.md`. Comprueba `test "$HERDR_ENV" = 1`; si falla, dilo y para. Sigue por la primera tarea sin hacer. No repitas la investigación: lo decidido aquí solo se reabre si falla una prueba.

**Lo que autorizó el usuario el 25-12-2026** (sus palabras, en la sección 5):

- **Herdr y `herdr-job`**, solo para los agentes y trabajos de este plan. El usuario abre Herdr en persona; ninguna sesión arranca ni para su servidor. Todo lo demás que su `CLAUDE.md` global apaga sigue apagado.
- **Commit y push** de cada avance en la rama `feat/infant-wbm-humangem`, solo con rutas de `infant_wbm/`. Nada a `main` y ningún PR.
- **Implementaciones propias** cuando una pieza falle, sin volver a preguntar.

**Reglas fijas**

- **El repositorio de GitHub es público.** No subas datos personales, rutas `/home/...`, datos de terceros ni archivos de más de 5 MB.
- **Hay dos cambios del usuario sin confirmar** en `infant_wbm/reports/`, los que empiezan por `Foundation graph model -`. No los toques ni los incluyas en un commit.
- **Como máximo 12 hilos de cómputo** en total. Termina procesos por su número, nunca con `pkill -f`.
- **El `CLAUDE.md` global del usuario sigue valiendo entero**, salvo lo que autoriza la lista anterior.
- **Descargas** solo de fuentes oficiales, con un agente de usuario genérico. Nada de Sci-Hub.
- **Llama a Python directamente**, con `.venv/bin/python` o `poc/.venv/bin/python`, para que nadie cambie los entornos a mitad de una corrida.
- **Código, pruebas, notas e informe en inglés.** Al usuario se le habla en español.
- **Pregunta al usuario solo** para publicar fuera de git, borrar algo que no creó este plan, cambiar una decisión de la sección 11 o gastar dinero.

## 3. Contexto

El objetivo es muestrear los flujos de Human-GEM, refinándolo si hace falta, y entregar el resultado como un grafo listo para PyTorch Geometric (PyG). Lo impedían dos cosas:

- **Velocidad.** El único muestreo de Human-GEM 2.2.0 con convergencia documentada que encontré, el de [RAVEN](https://github.com/CompMetEng/raven-docs/blob/main/docs/parameter-tuning/studies/sampling-convergence-calibration.md) (23-12-2026), necesita 4 horas por corrida. OptGP, el método de `src/step03_flux_sampling.py`, no converge a escala humana ([PMC6718391](https://pmc.ncbi.nlm.nih.gov/articles/PMC6718391/)).
- **Formulación.** Tal como se distribuye, Human-GEM tiene todos los intercambios abiertos, convierte NADH en NADPH gratis y deja girar en círculo a 2.090 reacciones. Sus muestras no describen ninguna célula.

Las dos están resueltas en memoria, y también una versión reducida del grafo (2 corridas y parte de las estructuras 3D). Este plan lo convierte en código del proyecto, con pruebas, muestras guardadas, el grafo completo y un informe.

## 4. Lo que ya funciona (medido en esta máquina)

| Qué se muestrea, 10.240 muestras | Dimensión | Tiempo, 3 hilos | Muestras efectivas del flujo más lento | R̂ máximo |
|---|---|---|---|---|
| Human-GEM 2.2.0 completo, crecimiento ≥ 90 % del máximo | 4.563 | 49 s | 4.340 | 1,0098 |
| Hígado en ayuno, sano | 2.758 | 26 s | 7.208 | 1,0049 |
| Hígado en ayuno, PKU leve | 2.758 | 34 s | 5.743 | 1,0063 |
| Hígado en ayuno, PKU clásica | 2.758 | 28 s | 7.960 | 1,0039 |
| La persona virtual más ajustada y otras dos de las más ajustadas | 2.758 | 29–43 s | ≥ 6.577 | ≤ 1,0047 |

R̂ compara las cadenas entre sí y debe quedar bajo 1,01. Son las corridas del 25-12-2026 con el código corregido, varias a la vez. Quitar los bucles añade 12–16 s, y arrancar, unos 20 s. En 4 horas RAVEN obtiene entre 406 y 1.272 muestras del modelo completo, en otra máquina y con otro medio.

- **Método:** recorrido por coordenadas (*hit-and-run*) con 12 bases dispersas, elegidas en una corrida corta y luego congeladas, con núcleo en C++. Es exactamente uniforme en flujo neto. Adapta a [Hazelton 2015](https://arxiv.org/abs/1501.02514) y [2021](https://doi.org/10.1093/biomet/asaa083), con la regla de intercambio de [Schork y Gondzio](https://webhomes.maths.ed.ac.uk/~gondzio/reports/ipmBasis.pdf). No encontré ningún uso previo en redes metabólicas.
- **Preparación nueva:** la anterior fallaba con medios realistas, porque juntaba límites de tamaño muy distinto en un solo programa lineal. Ahora un programa trata los límites nulos y otro, pequeño, los demás. Qué flujos son siempre nulos, y la dimensión, se demuestran con aritmética exacta en menos de 1 s.
- **Revisado a fondo:** un agente independiente intentó romperlo, encontró siete defectos y los corrigió. Todas las cifras de la tabla usan su versión.

**La instancia**

| Capa | Contenido | Comprobado |
|---|---|---|
| Base | Human-GEM 2.2.0 (16-12-2026); la 2.1.1 queda como control | Las dos se muestrean |
| 108 límites corregidos | 60 reacciones que los autores ya retiraron en su rama de desarrollo, 30 que cierran conversiones imposibles y rutas falsas de fenilalanina y BH4, 13 sentidos según las energías libres que publica el propio modelo, y 5 más | Las 9 conversiones imposibles probadas dan 0; se conservan las 57 funciones esenciales |
| Hígado adulto en ayuno nocturno | 2 reacciones que faltan (glucógeno fosforilasa y triglicérido de VLDL), 4 totales (aminoácidos, cetonas, gluconeogénesis y gasto de ATP), límites con fuente en mmol por gramo de hígado seco y hora, y cierre de lo que el hígado no expresa (< 1 nTPM) | Factible en sano, PKU leve y PKU clásica |
| Bucles | Muestreo uniforme y, en cada muestra, el menor flujo equivalente para las 1.851 reacciones que pueden girar | Ningún flujo pasa de 1,5 en las seis corridas del hígado; antes, la mediana de unas 2.000 reacciones pasaba de 10 |
| Personas virtuales | 20 personas, cada una en versión sana y PKU, con sus flujos sorteados de las medias y desviaciones publicadas | Las 40 combinaciones son factibles, y la más ajustada converge a la primera |

**Qué es dato y qué es resultado.** PAH, la transaminación y la captación de tirosina se fijan de antemano, con datos publicados y, en parte de la PKU, con mi criterio: su diferencia entre sano y PKU no es una predicción. La captación de fenilalanina se fija solo en sano; en PKU tiene un rango ancho. El modelo calcula lo que se sigue de ellas, como la degradación de tirosina (baja a la mitad), el reciclaje de BH4 y el reparto entre fenilpiruvato y fenil-lactato.

**Contraste externo.** En células HepG2, los mejores valores medidos del crecimiento y de 23 intercambios obligan por sí solos a PAH a llevar entre 5,2 y 5,8 µmol/g/h, sin decirle nada al modelo sobre PAH.

## 5. Tus instrucciones, que rigen todo el plan (literales)

### 5.1 Sobre los métodos

> "If come across limitations, instabilities, inconsistencies, singularities,  ,bugs, performance issues  or ill formulations, you can formulate you own implementations, make fixes, tweaks and improvements., also you can consider re-implement in high-performing languages or frameworks  like  https://clarabel.org/stable/ https://github.com/oxfordcontrol/Clarabel.rs  https://highs.dev/ https://www.cvxgrp.org/scs/# https://jump.dev/JuMP.jl/stable/, https://github.com/NVIDIA/cuopt , https://petsc.org/release/, https://numerics.mathdotnet.com/, https://netlib.org/scalapack/"

**Cómo se aplica:** se corrige o reimplementa la pieza que falle sin volver a preguntar, y se anota en el informe. Una herramienta nueva entra solo si arregla un problema medido o es al menos 1,5 veces más rápida con el mismo resultado.

| Herramienta | Decisión | Motivo |
|---|---|---|
| C++ (AVX2) | **Núcleo de muestreo** | 2,4 veces más rápido que Numba con 8 hilos, con resultados idénticos |
| HiGHS | **Programas lineales** | El único de los probados que acertó tanto en el modelo del proyecto como en Human-GEM |
| Numba | **Respaldo sin compilador** y muestreador de contraste | Se instala con pip |
| Clarabel / Clarabel.rs | Solo contraste | Falla en Human-GEM |
| cuOpt | Más adelante | Solo compensa con modelos de cuerpo entero; no se ejecutó |
| SCS | No | Precisión por defecto de 1e-4; aquí hace falta más |
| JuMP | No | Llama a los mismos solucionadores y añade Julia sin ganar velocidad |
| PETSc, ScaLAPACK | No | Son para memoria distribuida; aquí la preparación tarda segundos |
| Math.NET | No | Requiere .NET y no tiene factorización dispersa |

### 5.2 Sobre el resultado final

> "In the final results, the metabolic network should be saved in a format suitable, compatible and recommendable to be consumed or input to geometric  pytorch  and other geometric deep learning frameworks. This results graph should contain all the sampled flux distributions, also all the informations and data of the genome scale metabolic reconstruction HUMAN-GEM, including GPR, genes, formulas, names, descriptions, thermodynamics,  proteins information, charges(-/+), number of carbons, 3d structures, among others, include all the informations and data."

**Cómo se aplica:** el resultado final es un grafo heterogéneo con todo lo pedido. Donde no existe el dato, queda marcado como ausente, nunca como cero.

| Pediste | Qué lleva el grafo | Cobertura medida |
|---|---|---|
| Todas las distribuciones de flujo | Una matriz por corrida, muestras × reacciones, y su resumen en cada reacción | 58 corridas de 10.240 muestras, y una más aparte |
| GPR | Regla original, árbol lógico y un nodo por cada combinación de genes que actúan juntos | 7.512 reacciones con regla, 2.913 combinaciones |
| Genes | Identificadores, función, expresión en 51 tejidos, esencialidad y enfermedades hereditarias | 2.859 genes |
| Proteínas | Secuencia, función, cofactores, sitios activos, dominios, cinética publicada y vector ProtT5 | 2.851 de 2.852 en UniProt |
| Fórmulas, cargas (−/+) y número de carbonos | Por metabolito y por compuesto, con los demás elementos y la masa | Carga 100 %, fórmula 99,8 %, carbonos 98,5 % (en fórmulas genéricas, solo la parte explícita) |
| Nombres y descripciones | Nombre de cada nodo, salvo una proteína que UniProt retiró; textos de ChEBI, ENZYME, NCBI Gene y UniProt | Descripción: genes 99,9 %, proteínas 98 %, reacciones entre 50 y 65 % (dos conteos por conciliar), compuestos 46 % |
| Termodinámica | Energía de formación y de reacción, error, pKa, pH y potencial de cada compartimento | Reacciones 62 %, compuestos 38 % |
| Estructuras 3D | Átomos y enlaces de cada compuesto; residuos de cada proteína | Compuestos 82 %, proteínas 98,6 % |
| Todo lo demás de Human-GEM | Identificadores, EC, referencias, notas, control de calidad e historial de curación | Reconstruido con 0 diferencias |

### 5.3 Sobre la persistencia y Herdr

> "Tweak and improve the plan so you can store partial results while you make gradual progress throughout all your tasks, persist partial results, commit and push all your partial progress. Also we have locally installed herdr, the multiplexer for durable persistent resilient agentic execution in parallel simultaneous terminals, rember that herdr in full suitable and agents ready,  so use it to persistently, durable, resiliently, reliable and robustly execute the complety plan. Write all your entire exahustive and comprehensive planification plan into a persistent md file in this repo, and consider that once you write the entire plan, im gonna close this session, and then open up a new one inside herdr. (https://herdr.dev/tui/docs/). once you write the plan stop, finish, then i should open the new herdr session."

**Cómo se aplica:** secciones 6 (guardar cada avance), 7 (ejecutar con Herdr) y 8 (tareas).

## 6. Cómo se guarda cada avance

**Herdr mantiene vivos los procesos si cierras la ventana, pero no si se reinicia el equipo o su servidor** ([documentación](https://herdr.dev/tui/docs/session-state/)). Por eso el seguro son el disco y git, y la terminal solo es comodidad.

| Qué | Dónde | Cuándo | Si se pierde |
|---|---|---|---|
| Código, pruebas y tablas | git, en `infant_wbm/` | Al terminar cada tarea, y al menos cada 30 minutos | `git restore --source=HEAD -- ruta`, solo con rutas propias; si falla el disco, se clona de GitHub |
| Estado del plan | `PROGRESS.md` y `lanes/*.md`, en git | En cada punto de guardado | Igual que el código. Las decisiones anotadas no se pueden regenerar |
| Resumen de cada corrida: semilla, convergencia, SHA-256 | `runs.csv`, en git, junto a este archivo | Lo escribe solo el supervisor; se sube cada 10 corridas | `campaign status --write` lo rehace desde los `DONE.json` |
| Muestras, estructuras, descargas y grafo | `~/data/pku_infant_wbm/`, fuera de git (unos 35 GB, porque el grafo lleva su propia copia de los flujos) | Al terminar cada unidad | Se recalcula con la misma semilla y se compara el SHA-256 |

**Unidad de trabajo.** Lo más pequeño que se guarda por separado: una corrida (cerca de 1 minuto), 100 compuestos en 3D, 100 proteínas o una parte del grafo. Un corte pierde como mucho la unidad en curso de cada terminal.

**`src/pku_wbm/campaign.py`** ejecuta unidades. Amplía el patrón de `screen/stages.py` (marcas `DONE`) y de `screen/table.py` (escribir aparte y renombrar):

1. **Reserva** la unidad con `flock` sobre su `.lock`, que nunca se borra. Ya con la reserva, vuelve a mirar si existe `DONE.json`. Si el proceso muere, el sistema la libera solo, siempre que no queden procesos hijos: dentro de una unidad se usan hilos, o subprocesos que no hereden el `.lock`.
2. **Cuenta el intento** en `attempts.json` antes de empezar. Con 3 intentos sin terminar, por error o por muerte del proceso, marca `FAILED.json` y sigue con las demás.
3. **Escribe** en `*.part`, fuerza el volcado a disco y renombra. Un archivo con su nombre final está siempre completo. Los `*.part` de una unidad se borran solo después de reservarla.
4. **Cierra** con `DONE.json`, lo último que se escribe: parámetros, semilla, SHA-256 de cada salida, de la instancia y del código que la produjo, commit, comprobaciones y segundos.
5. **Al reanudar**, salta lo que tenga un `DONE.json` con los mismos parámetros, instancia y código. Si el código cambió, la unidad se repite, para no mezclar versiones.

**Tipos de unidad.** Cada uno se declara en `config/human_gem_campaign.yaml` con su función, su entorno y su lista de unidades; cada carril escribe solo su `run_unit(params, out_dir)`:

| Tipo | Función | Entorno |
|---|---|---|
| `sampling` | `pku_wbm.sampling.run:run_unit` | `.venv` |
| `compounds` | `pku_wbm.graph.compounds:run_unit` | `poc/.venv` |
| `proteins` | `pku_wbm.graph.proteins:run_unit` | `poc/.venv` |

**Órdenes:** `python -m pku_wbm.campaign work --kind K --threads N` (termina con código 0 cuando no queda nada por hacer), `verify` (recalcula los SHA-256), `retry ID` y `status [--write]`. `status --write` rehace `runs.csv` y la tabla de corridas de `PROGRESS.md`; nunca toca `lanes/`. Solo lo ejecuta el supervisor.

**`scripts/checkpoint.sh "mensaje" ruta...`** es la única forma de confirmar y subir. Funciona con varios agentes sobre la misma carpeta:

```bash
#!/usr/bin/env bash
# Commit exactly these paths (given from the repository root) and push. Safe with several agents in one tree.
set -euo pipefail
(( $# >= 2 )) || { echo 'usage: checkpoint.sh "message" path...' >&2; exit 2; }
cd "$(git rev-parse --show-toplevel)"; msg=$1; shift; P=("$@")
no(){ echo "refused: $1" >&2; git reset -q -- "${P[@]}"; exit 2; }
export GIT_TERMINAL_PROMPT=0
[[ $(git branch --show-current) == feat/infant-wbm-humangem ]] || { echo "refused: wrong branch" >&2; exit 2; }
exec 9>"$(git rev-parse --git-path hgs.lock)"; flock -w 900 9 || { echo "busy: another checkpoint holds the lock" >&2; exit 3; }
git add -A -- "${P[@]}"
names(){ git -c core.quotePath=false diff --cached --no-renames --name-only "$@" -- "${P[@]}"; }
while IFS= read -r f; do
  [[ $f == infant_wbm/* ]] || no "outside infant_wbm: $f"
  [[ $f != "infant_wbm/reports/Foundation graph model - "* ]] || no "belongs to the user: $f"
done < <(names)
mapfile -t F < <(names --diff-filter=ACM)
for f in "${F[@]}"; do (( $(stat -c %s -- "$f") <= 5000000 )) || no "over 5 MB: $f"; done
private='(^|[^[:alnum:]])/home/[a-z]+|-home-[a-z]+-|@gmail[.]com|sk-ant-[a-z0-9]|AKIA[0-9A-Z]{16}|PRIVATE[ ]KEY'
if (( ${#F[@]} )); then rc=0; git --literal-pathspecs grep --cached -nIE "$private" -- "${F[@]}" || rc=$?; (( rc == 1 )) || no "private data, or the scan failed"; fi
git diff --cached --quiet -- "${P[@]}" || git commit -q -m "$msg" -- "${P[@]}" 9>&-
timeout 120 git push -q origin HEAD 9>&- || { echo "committed, NOT pushed: read the error above" >&2; exit 4; }
```

- **Código de salida 4:** el commit está hecho y falta subirlo. Si fue la red, sube con el siguiente punto de guardado. Si GitHub lo rechazó porque la rama remota avanzó, los carriles siguen con commits locales y el supervisor avisa al usuario. Nadie fuerza la subida.
- El mensaje lleva la línea de coautoría que indique la sesión que lo ejecuta.
- **`.gitignore`:** la raíz ignora `*.csv`, `*.json` y `*.png`. En `infant_wbm/.gitignore` se añade `!docs/plans/**/*.csv`. Las figuras siguen fuera de git, como hasta ahora; se regeneran con su script.

**Mismo resultado al repetir.** Las cadenas ya dan lo mismo con cualquier número de hilos. Al quitar bucles, en cambio, el reparto entre hilos cambiaba valores en torno a 1e-9. Se corrige con 64 bloques fijos de muestras, cada uno con su propio solucionador.

## 7. Cómo se ejecuta con Herdr

| Quién | Nombre en Herdr | Qué hace | Escribe solo en | Hilos |
|---|---|---|---|---|
| Supervisor (la sesión que abres) | `hg-supervisor` | Base, integración, corridas, informe, `PROGRESS.md` | `campaign.py`, `scripts/`, `config/sources.yaml`, `config/human_gem_campaign.yaml`, `pyproject.toml`, `uv.lock`, `.gitignore`, `reports/`, `docs/` | 3 |
| Carril del muestreador | `hg-sampler` | Tareas S1–S6 | `src/pku_wbm/sampling/`, `tests/test_sampling.py`, `lanes/sampler.md` | 3 |
| Carril del hígado | `hg-liver` | Tareas L1–L9 | `src/pku_wbm/liver/`, `config/human_gem_corrections.csv`, `config/liver_fasting_bounds.csv`, `tests/test_liver_instance.py`, `lanes/liver.md` | 3 |
| Carril del grafo | `hg-graph` | Tareas G1–G9 | `src/pku_wbm/graph/`, `scripts/build_results_graph.py`, `tests/test_results_graph.py`, `lanes/graph.md` | 3 |
| Trabajos de cómputo | `hg-runs:w1` a `w3` | Corridas, cuando los carriles terminan | `~/data/pku_infant_wbm/` | 3 cada uno |

Todos comparten la misma carpeta, sin *worktrees*: los entornos `.venv` importan el código de esta carpeta, y una copia aparte usaría en silencio el código equivocado. A cambio, ningún agente usa `git stash`, `checkout`, `reset`, `rebase` ni `add` por su cuenta.

**Lanzar los carriles** (repetible; no duplica uno vivo):

```bash
cd ~/repositories/Graph_Neural_Networks_and_Phenylketonuria; P=infant_wbm/docs/plans/2026-12-25-human-gem-sampling
herdr agent rename "$HERDR_PANE_ID" hg-supervisor
for a in sampler liver graph; do
  herdr agent get "hg-$a" >/dev/null 2>&1 && continue
  ws=$(herdr workspace create --cwd "$PWD" --label "hg-$a" --no-focus); pane=$(jq -r .result.root_pane.pane_id <<<"$ws"); sleep 2
  herdr agent start "hg-$a" --kind claude --pane "$pane" --timeout 120000
  herdr agent prompt "hg-$a" "Eres el carril $a del plan $P/README.md, que el usuario autorizó a ejecutar con Herdr. Lee ese archivo entero y $P/lanes/$a.md. Haz las tareas de tu carril en orden, desde la primera sin marcar. Escribe solo en tus carpetas. Al terminar cada tarea, corre su prueba, actualiza $P/lanes/$a.md y guarda con infant_wbm/scripts/checkpoint.sh. Decide según el plan y anota cada decisión; no esperes respuesta." \
    --wait --until working --until blocked --timeout 60000 || herdr agent read "hg-$a" --lines 40
done
```

Los agentes heredan tu configuración de Claude Code, que no pide permisos, así que no deberían quedarse parados.

**Vigilar.** Un proceso en segundo plano por carril: `herdr agent wait hg-sampler --until idle --until done --until blocked --timeout 3600000`. Si vence, se vuelve a lanzar. Cuando avisa, el supervisor lee `lanes/sampler.md` y `git log`. **El estado del agente no prueba que haya terminado: lo prueban las tareas marcadas y sus pruebas.** Si quedan tareas, le pide que siga, también con `--wait --until working --until blocked --timeout 60000`, y solo entonces vuelve a vigilar.

**Lanzar las corridas:**

```bash
for w in 1 2 3; do herdr-job run hg-runs -w w$w -c ~/repositories/Graph_Neural_Networks_and_Phenylketonuria/infant_wbm --log -- "bash scripts/worker.sh sampling 3"; done
herdr-job wait hg-runs:w1 --done -t 14400     # en segundo plano, uno por ventana
```

Mientras corren, el supervisor deja en segundo plano una espera que termina cuando hay 10 `DONE.json` más; entonces ejecuta `campaign status --write`, sube `runs.csv` y `PROGRESS.md`, y la vuelve a lanzar.

`scripts/worker.sh TIPO HILOS` elige el entorno de Python según el tipo, fija `OMP_NUM_THREADS`, `OPENBLAS_NUM_THREADS` y `NUMBA_NUM_THREADS`, llama a `campaign work` y, si termina con un código distinto de 0, lo relanza hasta 5 veces con pausas crecientes.

**Recuperación**

| Qué pasa | Qué sobrevive | Qué se hace |
|---|---|---|
| Cierras la ventana | Todo sigue corriendo | `herdr` |
| Muere un trabajo | Las unidades terminadas | `worker.sh` lo relanza; si no, `herdr-job run ... --replace` |
| Un agente muere | git, `lanes/*.md` y el disco | El supervisor repite el bloque de lanzamiento, que solo crea los que faltan |
| Un agente sigue vivo, pero atascado, sin contexto o sin haber recibido la orden | Lo mismo | El supervisor lee su pantalla con `herdr agent read hg-X --lines 40`. Si basta, repite la orden. Si no, `herdr agent rename hg-X --clear`, cierra ese espacio con `herdr workspace close ID` (el ID sale de `herdr workspace list`) y repite el bloque |
| Muere la sesión supervisora | Carriles y trabajos siguen | Abres `claude` y pegas «Continúa el plan...» |
| Se reinicia el equipo o el servidor de Herdr | Disco y git; los procesos, no | Los pasos de la sección 1; el supervisor relanza carriles y trabajos |
| Se agota el límite de uso de Claude | Los trabajos de cómputo siguen | Al renovarse, Claude Code continúa solo; el supervisor comprueba que cada carril siga |
| No hay red | Los commits locales | El siguiente punto de guardado sube todo |
| Git dice que existe `.git/index.lock` | Todo; solo falla el punto de guardado | Se repite a los 10 segundos. Si sigue y `pgrep -x git` no muestra ningún proceso, el supervisor borra solo ese archivo |

**Contexto de cada agente.** `lanes/<carril>.md` tiene siempre cuatro apartados: hecho, siguiente paso, decisiones y problemas abiertos. Quien lo lea debe poder seguir sin la conversación.

## 8. Tareas

Cada tarea termina con su prueba en verde y un punto de guardado. El mensaje de commit empieza por `infant_wbm: ` y nombra lo que añade.

**Fase 0. Rescate** (la sesión que escribió este plan; después se detiene)

| | Tarea | Hecho cuando |
|---|---|---|
| 0.1 | Este archivo, `PROGRESS.md` y `lanes/*.md` | Están en git |
| 0.2 | Código probado a `prototypes/human_gem/` (anexo D) | Compila, y `demo.py` reproduce los números de control en 1 minuto |
| 0.3 | Hallazgos de los agentes, con sus fuentes, a `research_notes/Sampling Human-GEM/`, y el diccionario de datos del grafo | Sin rutas ni datos privados |
| 0.4 | Registros completos comprimidos a `~/data/pku_infant_wbm/provenance/`, fuera de git | SHA-256 anotado en `PROGRESS.md` |
| 0.5 | `scripts/checkpoint.sh` y la regla de `.gitignore` | En un clon desechable, acepta `config/sources.yaml`, sube un cambio válido y rechaza cinco: más de 5 MB, una ruta `/home/`, un archivo del usuario, uno fuera de `infant_wbm/` y una llamada sin rutas |
| 0.6 | Commit y push de todo lo anterior, con ese script | `git status` solo muestra los dos cambios del usuario |

Si `prototypes/human_gem/` no existe, la fase 0 no terminó. La nota de memoria `human-gem-sampling-plan` dice dónde están los registros originales, que Claude Code borra a los 30 días.

**Fase 1. Base** (supervisor, unos 20 minutos)

| | Tarea | Hecho cuando |
|---|---|---|
| 1.1 | `scripts/worker.sh` | Relanza un proceso muerto y respeta el número de hilos |
| 1.2 | Dependencias: extra `sampling = ["numba>=0.68", "safetensors"]`, con `uv sync --inexact --extra sampling --extra uncertainty --extra thermo`; en `poc/`, `safetensors`, `mlcroissant` y `pyg-lib` | Se importan en su entorno; las pruebas que ya había siguen pasando |
| 1.3 | Entradas de `sources.yaml` para las fuentes del anexo C con dirección fija; descarga de `human_gem_2_2_0` (con `dest: Human-GEM-2.2.0`, para no pisar la 2.1.1) y `hepg2_exchange` | `fetch_inputs.py` las da por válidas |
| 1.4 | `campaign.py` y `tests/test_campaign.py` | Se mata un trabajador con `kill -9` a mitad de una unidad: al reanudar solo se repite esa, y el SHA-256 final es idéntico |
| 1.5 | Paquetes `sampling/`, `liver/` y `graph/` con las firmas de la sección 9; `config/human_gem_campaign.yaml` con los tipos y las corridas; una corrida de ejemplo en el formato de 9.4, hecha con `demo.py` | Se importan, y el grafo ya tiene con qué probarse |
| 1.6 | Lanzar los tres carriles | `herdr agent list` los muestra trabajando |

**Fase 2. Tres carriles a la vez** (unos 75 minutos)

| | Tarea | Hecho cuando |
|---|---|---|
| S1 | `polytope.py`: `prep`, `exact_clean` y `prove` de `prep_fixed.py` | Dimensiones exactas de la sección 14; rechaza límites contradictorios y nombra las reacciones |
| S2 | `_sweeps.cpp` y `sparse_chr.py`: `setup`, `chains` y `sample3` de `prep_fixed.py`, con el núcleo de `lab.py` | Cubo, símplex y losas con error tipificado de 0,9 a 1,1; mismas muestras con 1 y con 3 hilos; sano y PKU con la misma semilla, independientes |
| S3 | `loops.py`: `loopset` y `completeall` de `lab.py`, en 64 bloques fijos | 1.851 reacciones con bucles en el hígado; mismo SHA-256 con 1 y con 3 hilos |
| S4 | `diagnostics.py`: `verdict` y `chordcheck` de `prep_fixed.py`, y `fdiag` de `lab.py` | Marca una pared movida un 0,1 %, unas cadenas paradas y un valor no numérico |
| S5 | `billiard.py`: el billar de `prep_fixed_tests.py`; el de `billiard_cpu.py` no llega al centro en Human-GEM | Coincide con el muestreador principal en el hígado: diferencia tipificada RMS < 1,06 y máxima < 6 |
| S6 | `tests/test_sampling.py` completo | En verde, con hopsy en *E. coli* core e iJO1366 |
| L1 | `human_gem_corrections.csv` (108 filas) y `liver_fasting_bounds.csv` (anexo A) | Cada fila tiene motivo y fuente |
| L2 | `model.py`: `union22`, `refine` y `add_row` de `lab.py` | 8.353 × 12.683; las 9 conversiones imposibles dan 0 |
| L3 | `bounds.py` y `build.py`: `liver_bounds`, `measured`, `liver_genes`, `close_blocked`, `reconcile` y `person22` | Dimensión 2.758 en sano, leve y PKU; 421 reacciones cerradas por genes y 1.695 bloqueadas. **Instancia `v0` guardada en disco** |
| L4 | `acceptance.py`: `defects`, `tasks` e `inborn` | 57 de 57 y 265 de 265 funciones; 10 de 17 errores congénitos |
| L5 | `hepg2.py` | PAH obligada a 5,2–5,8 µmol/g/h |
| L6 | `tests/test_liver_instance.py`, sobre `v0` | En verde |
| L7 | Segunda pasada de curación, 45 minutos como máximo | Lo que mejore, sin perder ninguna conversión, función ni error congénito de L2 y L4. El tamaño y la dimensión sí pueden cambiar |
| L8 | Reserva de grasa del hígado como segunda fuente de VLDL | La secreción media medida cabe |
| L9 | **Instancia `v1` guardada en disco**, con los límites de todas las corridas | Las 40 personas son factibles; números nuevos anotados |
| G1 | Descargas: las de dirección fija, con `fetch_inputs.py --only`; UniProt, AlphaFold, Rhea, MetaNetX y Reactome, que se piden por identificador, con `download.py`, en bloques de 100 | Fecha y SHA-256 de cada bloque. Una proteína sin modelo se anota como ausente, no es un fallo |
| G2 | `core.py` | Human-GEM se reconstruye con 0 diferencias |
| G3 | `compounds.py`, en bloques de 100 | 3.358 estructuras y 3.353 en 3D |
| G4 | `proteins.py`, en bloques de 100 | 2.851 fichas y unos 2.812 modelos |
| G5 | `thermo.py`, en `.venv` | Energía utilizable en 7.884 reacciones con la base reducida de eQuilibrator |
| G6 | `describe.py` | Conteo único de reacciones sin texto (hoy, 4.485 o 6.298) |
| G7 | `bundle.py` | `check()` en verde y los 10 errores sembrados, detectados |
| G8 | `pyg.py` | Entrena una red heterogénea y una red 3D |
| G9 | `tests/test_results_graph.py`, que se salta donde no haya PyTorch (`pytest.importorskip`) | En verde |

Mientras S1–S3 no estén listas, el carril del hígado usa el muestreador de `prototypes/human_gem/`; mientras L3 no lo esté, S3 y S5 usan el hígado de ahí. No se ejecutan dos `fetch_inputs.py` a la vez: cada uno reescribe `MANIFEST.tsv` entero.

**Fase 3. Primer resultado de punta a punta** (supervisor, unos 20 minutos). Empieza en cuanto están S1–S4, L1–L3, G2, G7 y G8, sin esperar al resto.

| | Tarea | Hecho cuando |
|---|---|---|
| 3.1 | `scripts/run_flux_sampling.py --instance v0`; persona media, sana y PKU | Números de la sección 14 |
| 3.2 | Grafo con esas dos corridas | `check()` en verde |
| 3.3 | Primer borrador del informe | Subido. Desde aquí ya hay un resultado completo que enseñar |

**Fase 4. Corridas** (tres trabajos, unos 35 minutos; necesita L9)

| | Tarea | Hecho cuando |
|---|---|---|
| 4.1 | 59 corridas (sección 9.5) con `--instance v1` | Todas con `DONE.json` y todos los controles en verde; `runs.csv` se sube cada 10 |
| 4.2 | 23 corridas de predicción, quitando un flujo medido cada vez | Tabla de medido frente a muestreado |
| 4.3 | Contraste PKU–sano entre personas | Tabla con tamaño y signo del efecto |

**Fase 5. Grafo completo** (unos 20 minutos)

| | Tarea | Hecho cuando |
|---|---|---|
| 5.1 | Grafo con 58 corridas. La de Human-GEM 2.1.1 usa otra red y se guarda aparte, con su matriz y su resumen | `check()` en verde y balance ≤ 1e-6 desde las aristas en las 58 |
| 5.2 | Repetir con las 20 personas las dos advertencias medidas con 6: el clasificador por muestra y por persona, y la red frente a mínimos cuadrados | Cifras nuevas en el informe y en el grafo |
| 5.3 | Diccionario de datos, licencias y Croissant | Lo abren `safetensors` y `mlcroissant` |

**Fase 6. Cierre** (unos 30 minutos)

| | Tarea | Hecho cuando |
|---|---|---|
| 6.1 | Figuras e informe | Cada cifra sale de un archivo guardado |
| 6.2 | Revisión independiente: un agente nuevo recibe solo el informe, el grafo y las pruebas | Sus objeciones están resueltas o escritas en el informe |
| 6.3 | `README.md`, `docs/roadmap.md` y `PROGRESS.md` | Subidos |
| 6.4 | Cerrar los espacios `hg-*` creados por el plan | El usuario recibe un resumen en español |

**Tiempo.** Estimo entre tres y cuatro horas desde que arranques la sesión nueva. Alrededor de una hora es cómputo puro: 20 minutos para las 59 corridas con tres trabajos, 9 para las de predicción, 18 de descargas de AlphaFold y 13 de estructuras 3D. El resto es portar el código, probarlo y corregirlo.

## 9. Especificación técnica (todo bajo `infant_wbm/`)

### 9.1 Tablas, en `config/`

- **`sources.yaml`:** entradas del anexo C, que descarga `scripts/fetch_inputs.py --only`.
- **`human_gem_corrections.csv`:** id, ecuación esperada, límites, tipo (prueba, autores, energía o juicio), motivo y fuente. El código compara la ecuación antes de aplicar cada cambio, porque 2.2.0 invirtió 38 reacciones.
- **`liver_fasting_bounds.csv`:** id, condición, mínimo, máximo, media, desviación, unidad, fuente y estado (medido o juicio), con el estilo de `clinical_constants.csv`.
- **`human_gem_campaign.yaml`:** una entrada por corrida, con su semilla.

### 9.2 Instancia, en `src/pku_wbm/liver/`

- **`model.py`:** `load_model(version)`, `corrected(model)` y `liver(model)`. Carga con `load_mat_model` (`io/matlab.py`).
  - Añade `LIV_PYGL` (glucógeno + Pi → glucosa-1-fosfato) y `LIV_VTAG` (3 ácidos grasos + glicerol-3-fosfato + 3 ATP → triglicérido de VLDL).
  - Añade cuatro totales: `LIV_AA`, `LIV_KB`, `LIV_GNG` y `LIV_ATPM`, el gasto de ATP por encima del 45 % de la ATP sintasa.
  - Cierra el crecimiento y todo intercambio sin límite propio.
- **`build.py`:** `python -m pku_wbm.liver.build v0|v1` guarda la instancia en `results_dir()/human_gem_sampling/instances/<versión>/`: matriz, identificadores, límites de cada persona y condición, y SHA-256. El muestreador solo lee de ahí, nunca del código en edición. `v0` lleva la persona media en sus tres condiciones; `v1`, todas las corridas.
- **`bounds.py`:** `person_bounds(model, condition, person=None, window=0.1)`, en este orden:
  1. límites del anexo A;
  2. cierre de reacciones cuya regla genética es falsa sin los genes por debajo de 1 nTPM. ATP sintasa y citocromo oxidasa quedan abiertas, porque su regla exige isoformas que el hígado no expresa;
  3. cierre exacto de los flujos bloqueados;
  4. valores factibles más cercanos a las medias medidas;
  5. ventana de ±0,1 desviaciones alrededor de ellos.

  La persona *k* sortea con `default_rng([k, 7])` una normal recortada a ±2 por flujo medido, en orden alfabético, y la misma en sano y PKU.
- **`acceptance.py`:** las pruebas del anexo B.
- **`hepg2.py`:** la célula HepG2 con el crecimiento y 23 intercambios medidos, tope de O₂ de 0,5 mmol/g/h (supuesto, no medido) y gasto de ATP ≥ 1. Con PAH al 3 % se abre la captación de tirosina; si no, no hay solución.
- **Segunda pasada de curación (L7):**
  - Cierra, de uno en uno, los desvíos que salvan a PC, G6PC1, HMGCS2, CPT1A, CPT2 y SLC25A20. Candidatos: MAR02377, MAR00761, MAR00762 y MAR01449. PCK1 solo puede ser correcto, porque el hígado también expresa PCK2.
  - Revisa las 18 reacciones que las muestras del hígado sano usan en contra de su energía. Casi todas son transportes, sobre todo de moléculas con carga negativa que entran a la mitocondria sin contraión: MAR08987 (pirofosfato), MAR03952, MAR04665, MAR04095 y MAR03971.

### 9.3 Muestreador, en `src/pku_wbm/sampling/`

- **`polytope.py`:** `prepare(S, lb, ub, ids, tighten=False)`. Los dos programas lineales, los flujos constantes por eliminación exacta, la fusión de flujos proporcionales, y la prueba en aritmética racional de la dimensión y de los flujos siempre nulos. Admite flujos fijos. Si los límites se contradicen o no dejan holgura, se detiene y nombra las reacciones.
- **`sparse_chr.py` y `_sweeps.cpp`:** `sample(problem, draws=10240, chains=64, burn=2000, thin=30, bases=12, seed=1, threads=3)`.
  - La mitad de las cadenas arranca en el centro y la otra mitad junto a vértices; las dos mitades deben coincidir.
  - Si solo falla la convergencia, sigue desde donde quedó con el doble de separación, hasta 3 veces.
  - La semilla se mezcla con una huella de los límites. Sin eso, sano y PKU con la misma semilla salen acoplados muestra a muestra (correlación de hasta 1).
  - Índices de 32 bits, rechazo de valores no numéricos y compilación con `g++` en `~/.cache/pku_wbm/`.
- **`loops.py`:** `remove_loops(S, lb, ub, v, threads)`. Detecta las reacciones que pueden girar y rehace cada muestra con el menor flujo equivalente, en 64 bloques fijos. Lo que quede por debajo de 1e-9 se guarda como cero exacto: ese ruido daba una falsa alarma de convergencia.
- **`diagnostics.py`:** mide y juzga cada corrida con los criterios de la sección 10. Usa el R̂ propio, porque el de hopsy falla con arviz 1.3.0.
- **`billiard.py`:** segundo muestreador, con otro algoritmo, solo para contrastar.

### 9.4 Programa `scripts/run_flux_sampling.py`

- **Opciones:** `--instance`, `--runs` (identificadores como `avg_healthy_s1` o `p07_pku`), `--draws`, `--threads` y `--out`.
- **Una corrida que no pasa todos los controles no se guarda como válida:** queda en `FAILED.json`, con el control que falló.
- **Salida de cada corrida,** en `results_dir()/human_gem_sampling/<versión>/runs/<id>/`. Es el contrato entre el muestreador y el grafo:

| Archivo | Contenido |
|---|---|
| `fluxes.safetensors` | `v`: flujos sin bucles, float32, muestras × reacciones que se mueven; `rxn`: posición de cada columna en la instancia; `v_uniform` y `rxn_uniform`: muestras uniformes de las reacciones con bucles |
| `summary.parquet` | Una fila por reacción, con su identificador: media, desviación, cuantiles, muestras efectivas y R̂ |
| `DONE.json` | Lo de la sección 6 |

### 9.5 Corridas

| Grupo | Corridas | Contenido |
|---|---|---|
| Persona media | 9 | Sano, PKU leve y PKU clásica, semillas 1, 2 y 3 |
| Personas `p00`–`p19` | 40 | Cada una sana y con PKU clásica |
| HepG2 | 2 | Normal y con PAH al 3 % |
| Sensibilidad | 8 | Tope al flujo total de 250 mmol/g/h en vez de quitar bucles (sano y PKU); sin filtro de genes (sano y PKU); ventana de ±0,5 desviaciones (sano y PKU); la otra cifra publicada de PKU; Human-GEM 2.1.1 |
| Predicción, fuera del grafo | 23 | Persona media sana. En cada una se quitan la ventana y el rango medido de un flujo, y queda solo su techo físico |

Todas llevan 10.240 muestras: con 2.560, R̂ pasa de 1,01 aunque el muestreo sea perfecto. El contraste PKU–sano se calcula entre personas, con tamaño y signo del efecto. No se usan valores p entre muestras simuladas, porque dan [falsos positivos](https://www.sciencedirect.com/science/article/pii/S1532046424000157).

### 9.6 Grafo de resultados, en `src/pku_wbm/graph/`

Una carpeta que no depende de ninguna librería, más una vista ya hecha para PyG:

```
humangem-liver-pku-graph-v1/
  graph.safetensors        aristas, atributos numéricos y máscaras de ausencia
  structures.safetensors   átomos, enlaces y residuos con coordenadas 3D
  detail.safetensors       pKa, formas protonadas, errores conjuntos, árbol GPR y referencias
  fluxes/run_*.safetensors todas las muestras, un archivo por corrida
  tables/*.parquet         nombres, textos, identificadores, enfermedades, funciones, historial, corridas
  pyg/hetero_data.pt       vista para PyTorch Geometric
  source/                  archivos originales de Human-GEM 2.2.0, también los que no pasan a tablas
  load_bundle.py  schema.json  croissant.json  README.md  LICENSES.md  checksums.sha256
```

- **Todo se une por identificador, nunca por posición.** Las tablas originales vienen en otro orden que el modelo; unirlas por posición etiquetaría mal entre el 92 y el 99 % de las filas.
- **Por qué safetensors:** se abre sin ejecutar código y sin cargarlo entero en memoria. Un `HeteroData` guardado como objeto no se abre en el modo seguro de PyTorch; guardado como diccionario, sí.
- **Nodos:** metabolito (8.349), compuesto (4.096), reacción (12.683, más la que añada L8), gen (2.859), proteína (2.852), enzima (2.913), total medido (4), compartimento (9) y subsistema (146).
- **Aristas:** sustrato (coeficiente negativo) y producto (positivo), enzima–reacción, gen–enzima, gen–proteína, metabolito–compuesto, reacción–total, y pertenencia a compartimento y subsistema.
- **Flujos:** float32, muestras × reacciones que alguna vez se mueven (unas 5.300); el resto es cero y se rellena al cargar. Unos 13 GB, más 4,4 GB de muestras uniformes de antes de quitar los bucles. En HepG2, que no tiene los cuatro totales, se calculan como suma de sus flujos antes de guardar.
- **Dos formas de usarlo:** un solo grafo cuya reacción lleva todas sus muestras, o un `Dataset` donde cada muestra es un grafo que comparte la topología (más de 24.000 grafos por segundo).

**Módulos:** `core.py`, `compounds.py`, `proteins.py`, `thermo.py`, `describe.py`, `download.py`, `formula.py`, `bundle.py` (`write` y `check`) y `pyg.py`. `formula.py` copia `parse_formula` y `ATOMIC_MASS` de `poc/pku_poc/graph.py`, porque `.venv` no tiene ese paquete, y completa los elementos que faltan (Ba, Br, As, Li, Y). Una fórmula con R o X lleva su masa marcada como parcial. `graph/__init__.py` no importa ningún submódulo. `scripts/build_results_graph.py --part P` construye una parte y la guarda en `results_dir()/human_gem_sampling/v1/graph_parts/P/`. Todas corren con `poc/.venv` (PyTorch, PyG, RDKit), salvo `thermo`, que usa `.venv`, donde está eQuilibrator.

**Avisos que van dentro del grafo**

- **Distinguir sano de PKU es trivial:** el flujo de PAH basta, porque es un dato de entrada. Cada reacción fijada de antemano lleva la marca `is_input`.
- **Las muestras no son personas.** Sin las entradas ni sus reacciones acopladas, un clasificador acertó el 95 % al repartir las muestras al azar, pero el 62 % en personas que no había visto (medido con 6 personas y la versión anterior del muestreador; se repite en 5.2). Reparto fijo: `p00`–`p13` para entrenar, `p14`–`p16` para validar y `p17`–`p19` para probar; la persona media, solo para entrenar.
- **El resumen de flujos es la respuesta, no una entrada.** Cada atributo va marcado como entrada u objetivo.
- **Hacen falta al menos 3 capas.** Con 2, la información de las proteínas no llega a las reacciones.
- **Las estructuras 3D son calculadas:** RDKit para los compuestos y AlphaFold para las proteínas, con su confianza por residuo. Para PAH se añaden dos estructuras experimentales (6N1K y 6HYC).

**Otros entornos.** JAX, TopoModelX, XGI, DeepHypergraph y e3nn pueden leer las mismas matrices en pocas líneas, según su documentación; no se ejecutaron. No hay adaptadores para DGL (sin cambios desde julio de 2025), jraph (archivado) ni TF-GNN (sin versiones desde mayo de 2024).

### 9.7 Informe

`reports/Sampling Human-GEM - healthy and PKU liver.md`, en inglés, con tablas, figuras, créditos y el diccionario de datos. Da siempre los valores usados, los flujos que hubo que mover y los errores congénitos que el modelo no reproduce.

## 10. Verificación

```bash
cd infant_wbm
.venv/bin/python -m pytest tests/test_campaign.py tests/test_sampling.py tests/test_liver_instance.py -m "not data and not slow"
.venv/bin/python -m pytest tests/test_sampling.py tests/test_liver_instance.py -m "data or slow"
.venv/bin/python scripts/run_flux_sampling.py --instance v0 --runs avg_healthy_s1 avg_pku_s1
poc/.venv/bin/python scripts/build_results_graph.py --part check
poc/.venv/bin/python -m pytest tests/test_results_graph.py
.venv/bin/python -m pku_wbm.campaign verify
```

| Prueba | Criterio |
|---|---|
| Correcciones | Las 9 conversiones imposibles dan 0; sin corregir, 2.2.0 permite 7 |
| Funciones del modelo | Listas de 2.2.0 dejando pasar H⁺: 57 de 57 y 265 de 265. Sin H⁺ fallan 77 de las 265, por contabilidad de protones |
| Errores congénitos | Al menos los 10 actuales; los que falten se nombran en el informe |
| Convergencia | R̂ < 1,01 y al menos 400 muestras efectivas en cada flujo muestreado y en cada flujo rehecho que se use en ≥ 1 % de las muestras. Ningún flujo parado |
| Mismo resultado desde cualquier inicio | Cadenas desde el centro y desde vértices: diferencia tipificada RMS < 1,25 y máxima < 6 |
| Distribución uniforme | Posición de cada muestra dentro de su cuerda: media 0,5 ± 0,003 y dispersión 1 ± 0,015 |
| Prueba exacta | La dimensión y los flujos siempre nulos, demostrados en aritmética racional en cada corrida |
| Condiciones independientes | Sano y PKU con la misma semilla: correlación entre muestras de igual número, RMS < 0,015 y máxima < 0,06 |
| Factibilidad | Balance ≤ 1e-6 y ningún límite violado, antes y después de quitar bucles |
| Respuestas conocidas | Cubo, símplex y losas de hasta 1.000 dimensiones: error tipificado RMS de 0,9 a 1,1 |
| Métodos independientes | hopsy en *E. coli* core e iJO1366; billar en el hígado: RMS < 1,06 y máxima < 6 |
| Reproducibilidad | Misma semilla, mismo SHA-256, con cualquier número de hilos |
| Cortes | Tras un `kill -9`, el resultado final es idéntico |
| Grafo sin pérdidas | Desde el grafo guardado se reconstruyen estequiometría, límites, anotaciones y las 7.512 reglas GPR con 0 diferencias |
| Grafo y flujos | El balance calculado con las aristas es ≤ 1e-6 en las 58 corridas del grafo |
| Grafo utilizable | Se abre con `weights_only=True`, pasa `validate()`, entrena una red heterogénea y una red 3D, `NeighborLoader` funciona con `pyg-lib`, y ninguna ausencia aparece como cero |
| Errores sembrados en el grafo | Se detectan los 9 ya probados y uno más: dos isómeros intercambiados, que tienen la misma fórmula |
| Química | Fórmula, carga y carbonos de cada estructura completa iguales a los del modelo |

## 11. Decisiones por defecto

- **Hígado adulto, no lactante:** los datos de catéter y trazadores son de adultos en ayuno.
- **PKU clásica:** hidroxilación de 0,13–0,95 µmol/kg/h ([PMID 9637722](https://pubmed.ncbi.nlm.nih.gov/9637722/)). Otro estudio da 4,8 ± 2,2 en todo el cuerpo ([PMID 2365821](https://pubmed.ncbi.nlm.nih.gov/2365821/)) y va como sensibilidad: se multiplica por 0,37, la parte del hígado (1,8 ± 0,8), y el máximo de PAH de esa corrida sube a 3,4. Sin ese ajuste, el hígado con PKU superaría al sano.
- **Los datos grandes no se publican.** Quedan en tu disco. A GitHub van el código, las tablas propias, los resúmenes y las notas. Cada campo del grafo lleva su licencia, y el mismo programa puede generar después una versión pública. De KEGG, HMDB, BiGG y Recon3D solo entran los identificadores.
- **20 personas virtuales.** Cada persona más cuesta unos 2 minutos de cómputo y 0,6 GB. Llegar a 100 llevaría cerca de una hora y 47 GB más.
- **`src/step03` a `step07` quedan fuera.** El mismo muestreador resuelve su modelo Recon3D reducido en unos 31 s por condición; se puede integrar después.

## 12. Límites que conviene saber

- **Los límites no son todos medidas del hígado aislado.** El oxígeno incluye el intestino, y donde no hay medida se usa el 25 % del flujo sanguíneo por la concentración en plasma. De la mayoría de los artículos solo se leyó el resumen.
- **Los sorteos no siempre encajan entre sí.** En 27 de las 40 combinaciones hubo que mover la secreción de VLDL más de media desviación. La captación de fenilalanina, que solo tiene medida en sanos, se movió en 16 de las 20 sanas.
- **Las reacciones rehechas al quitar bucles** dejan de ser una muestra uniforme: pasan a depender de las demás. No se puede saber qué transportador concreto mueve cada metabolito, así que se informa el transporte neto.
- **La convergencia se comprueba, no se demuestra.** Está demostrado que la distribución es la correcta y qué dimensión tiene, no que las cadenas mezclen siempre rápido. Por eso cada corrida pasa todos los controles de la sección 10. El modelo completo queda justo bajo el umbral de R̂ (1,0098).
- **Medidas muy estrechas.** El muestreo funciona con los 49 intercambios activos de Human-GEM 2.1.1 confinados a ±0,2 %. Con ±0,02 % el programa se niega por redondeo.
- **HepG2:** el fenilpiruvato con PKU pasa de 5,1 a 0,3 µmol/g/h si el tope de O₂ sube de 0,5 a 2,0. Se informa el sentido del cambio, no la cantidad.
- **Huecos del grafo:** 738 compuestos no tienen estructura (glicanos, proteínas, mezclas), PAH y QDPR no tienen energía fiable, y entre 4.485 y 6.298 reacciones no tienen texto propio, según el conteo.
- **El grafo sirve para entrenar, pero la red no gana al método clásico.** Una red pequeña aprende de él a rellenar flujos ocultos, aunque no supera a unos mínimos cuadrados que respeten el balance.
- **El grafo completo aún no se ha montado.** En memoria se usaron 2 corridas de 2.560 muestras, y estructuras 3D de 521 compuestos y 123 proteínas.

## 13. Trampas ya descubiertas

**Modelo**

- MAR04687 y MAR08097 están escritas al revés en 2.2.0 y ya van en el sentido correcto: no se corrigen.
- `reversibilityExceptions.tsv` lista energías poco fiables; esas reacciones nunca se fijan. El sentido solo se fija si la energía manda a cualquier concentración entre 1 µM y 10 mM, con dos desviaciones de margen y error ≤ 10 kJ/mol.
- Las listas de funciones son las de 2.2.0. Con las de 2.1.1 fallan pruebas correctas.
- Las exportaciones de pterinas (MAR10495, MAR10496 y MAR11957) esconden un defecto de QDPR si quedan abiertas.

**Muestreador**

- **No mezcles `lab.py` y `prep_fixed.py` sin cuidado.** Los dos guardan su núcleo compilado en una lista `_keep`; si una pisa a la otra, el núcleo se libera y las cadenas no se mueven. Los controles lo detectan. `demo.py` muestra cómo cargarlos juntos.
- `lab.py` es un único espacio de nombres: asignar una variable global corta (`mv`, `C`) puede romper una función.
- `conetight` y `sample2`, de `lab.py`, están superadas. Con un flujo fijo distinto de cero dan 3.943 dimensiones en vez de 3.950, y aceptan como óptimos unos límites contradictorios. Usa `prep` y `sample3`.
- Con índices de 16 bits el núcleo falla en silencio por encima de 65.535 grupos.
- No arranques cadenas en el extremo de un solo flujo: pueden quedarse ahí 3.000 barridos.
- Un flujo se fija solo si su valor es exacto; si no, dale un intervalo de ±0,2 % o más. Un suelo de crecimiento por encima del 99,99 % del máximo exige `tighten=True`.
- Edita los coeficientes en decimales. Una matriz reescalada en coma flotante hace fallar la prueba exacta.

**Grafo**

- PyYAML lee el óxido nítrico, `NO`, como `False`.
- La API normal de eQuilibrator descarga sola 1,3 GB cuando falta un compuesto. `thermo.py` abre directamente la base reducida que trae el paquete, como el prototipo.
- 453 energías publicadas tienen un error mayor de 1.000 kJ/mol: van como ausentes.
- El texto de enfermedad de UniProt está bajo `note`; leído de otra forma sale vacío para todas las proteínas.
- PyG desplaza al agrupar los atributos cuyo nombre contiene `index`, `batch`, `ptr`, `face` o `adj`. Los textos y las matrices irregulares van fuera de `HeteroData`, y `num_nodes` se fija siempre.
- `torch.cdist` da distancias asimétricas: usar `compute_mode="donot_use_mm_for_euclid_dist"`.
- El psyllium tiene 9,6 millones de carbonos: los conteos y masas van en escala logarítmica.
- `HGTConv` es muy lenta con muchos tipos de arista. `HeteroConv` con `GraphConv` funciona.

**Esta máquina**

- `.venv` tiene hopsy y eQuilibrator, y Numba tras la tarea 1.2; `poc/.venv` tiene Numba, PyTorch, PyG y RDKit. Instalar siempre con `--inexact`, para no borrar nada.
- 12 núcleos, 123 GB de memoria, RTX 3060 de 12 GB y unos 870 GB libres. No hay Julia, R, MPI ni .NET.

## 14. Números de control

Son de la instancia `v0`, anterior a L7 y L8. Los de `v1` se anotan en L9.

| Qué | Valor |
|---|---|
| Tamaño y límites cambiados | 8.353 × 12.683; 108 límites: 60 de los autores, 30 de pruebas, 13 de energía, 3 de vitamina E, 1 copia de PCBD1 y 1 sentido de los autores |
| Hígado | 421 reacciones cerradas por genes, 1.695 bloqueadas, dimensión 2.758, unos 4.990 flujos que se mueven |
| Bucles del hígado | 1.851 reacciones, dimensión 1.259 |
| Otras dimensiones | Human-GEM 2.1.1: 4.624; 2.2.0 con crecimiento ≥ 90 %: 4.563; Recon3D: 4.861; Recon3D del proyecto: 4.207; iJO1366: 582; *E. coli* core: 24 |
| Personas 0 a 20, sanas y con PKU | Las 42 combinaciones dan dimensión 2.758; holgura mínima, 0,051 (persona 11, sana) |

Medianas de la persona media, semilla 1, tras quitar los bucles, en mmol por gramo de hígado seco y hora:

| Flujo | Sano | PKU | ¿Dato de entrada? |
|---|---|---|---|
| Captación de O₂ | 0,301 | 0,301 | Sí |
| Salida de glucosa | 0,108 | 0,108 | Sí |
| ATP sintasa (MAR06916) | 1,20 | 1,21 | No |
| PAH (MAR08539) | 4,47e-4 | 6,87e-5 | Sí |
| Transaminación (MAR06725) | 1,13e-4 | 1,21e-3 | Sí |
| Captación de fenilalanina | 1,26e-3 | 1,98e-3 | Sí en sano; en PKU, solo un rango (5,9e-4 a 4,3e-3) |
| Captación de tirosina | 2,11e-3 | 1,36e-3 | Sí |
| QDPR (MAR03925 y MAR04523) | 2,3e-4 y 2,2e-4 | 3,4e-5 y 3,5e-5 | No |
| HPD (MAR06772) | 2,10e-3 | 9,95e-4 | No |
| Fenilpiruvato (MAR11438) | 4,4e-5 | 7,8e-4 | No |
| Fenil-lactato (MAR10440) | 4,7e-5 | 4,1e-4 | No |

## Anexo A. Datos medidos del hígado

Hígado de 1.500 g, 27 % de materia seca (405 g), en una persona de 70 kg. 1 mmol/min equivale a 0,148 mmol/g/h, y 1 µmol/kg/h, a 1,73e-4. El código completo, con los rangos y los demás límites, está en `lab.py`, funciones `liver_bounds` y `measured`.

| Flujo | Media ± desviación | Fuente (PMID) |
|---|---|---|
| Captación de O₂ | 2,0 ± 0,3 mmol/min | 16373281, 7614813, 8177052 |
| Salida de glucosa | 0,73 ± 0,08 mmol/min | 3193901, 10831183, 10469012 |
| Gluconeogénesis total | 0,43 ± 0,04 mmol/min | 10070020, 1948033 |
| Captación de lactato | 5,7 ± 0,7 µmol/kg/min | 10831183 |
| Captación de alanina | 1,8 ± 0,1 µmol/kg/min | 10831183 |
| Captación de glicerol | 0,08 ± 0,03 mmol/min | 10831183, 10329980 |
| Captación de ácidos grasos | 0,109 ± 0,06 mmol/min | 17053033 |
| Cetonas totales; 3-hidroxibutirato | 0,25 ± 0,05; 0,125 ± 0,03 mmol/min | 2336923; 4430728 |
| Urea | 242 ± 19 µmol/kg/h | 6742113 |
| Aminoácidos totales | 0,231 ± 0,044 mmol/min | 3193901 |
| Albúmina | 10 ± 2 g/día | 10642360, 16443881 |
| Fibrinógeno | 1,6 ± 0,2 g/día | 16443881 |
| Transferrina | 0,52 ± 0,05 g/día | 11316861 |
| Antitripsina | 1,2 ± 0,25 g/día | 301079, 307478, 10562938 |
| ApoA-I | 0,78 ± 0,16 g/día | 10428988 |
| Triglicérido de VLDL (10.385 por partícula) | 0,054 ± 0,035 mmol/min | 12475756, 22752024 |
| Citrato sintasa (MAR04145) | 0,43 ± 0,04 µmol/g húmedo/min | 24317120 |
| Piruvato carboxilasa (MAR04143) | 0,60 ± 0,11 µmol/g húmedo/min | 24317120 |
| Transaminación de Phe (sano, leve, PKU) | 0,65 ± 0,33, 3,5 ± 1,75 y 7,35 ± 3,7 µmol/kg/h: la mitad de lo publicado. Esa mitad y la desviación son juicio | PMC8298439 |
| PAH, sano | 3,0 ± 0,7 µmol/min | 10655515 |
| PAH, PKU clásica | 0,4 ± 0,2 µmol/kg/h | 9637722 |
| Captación de Phe, sano | 9,5 ± 1,2 µmol/min | 10655515 |
| Captación de Tyr, sano; en PKU × 41,1/64 | 14,3 ± 1,3 µmol/min | 10655515, 10870846 |

## Anexo B. Pruebas de la instancia

- **Nueve conversiones imposibles**, con todos los intercambios cerrados: NADH + NADP⁺ → NAD⁺ + NADPH en citosol, mitocondria, retículo y peroxisoma; NADH → NAD⁺ sin aceptor; acetato → acetaldehído + ½ O₂; xilulosa-5-fosfato + ADP → xilulosa + ATP; BH4 + NAD⁺ → qBH2 + NADH; y ADP + Pi → ATP.
- **Diecisiete errores congénitos.** El modelo pierde hoy la función en 10: PCK1 y PCK2 a la vez, FBP1, CPS1, OTC, ASS1, ASL, SLC25A15, HMGCL, ETFDH y APOB. No la pierde en 7: PCK1 solo, PC, HMGCS2, CPT1A, CPT2, SLC25A20 y G6PC1.
- **Trece sentidos fijados por energía:** MAR01341, MAR01342, MAR01343, MAR01352, MAR02124, MAR02958, MAR03010, MAR03012 y MAR04725, hacia delante; MAR01395, MAR06971, MAR08096 y MAR11506, hacia atrás.
- **Las otras listas** (60 de los autores, 30 de pruebas y 5 más) están en `lab.py`: `DEVEL_REMOVED`, `CURATION`, `VITE` y `union22`.

## Anexo C. Fuentes

| Fuente | Versión y dirección | Tamaño | Licencia |
|---|---|---|---|
| Human-GEM 2.2.0 | SysBioChalmers/Human-GEM, commit `142eb12c093b8c713967de3b3699e7a6d9196f13` | ~15 MB | CC BY 4.0 |
| HepG2 | SysBioChalmers/LiverCellMetabolismSimulation, commit `a288315273821ab9ef357f3eaf0810941cb44b5a` | pequeño | MIT |
| UniProtKB | 2026_04, `rest.uniprot.org/uniprotkb/accessions`, 30 llamadas | 31 MB | CC BY 4.0 |
| AlphaFold DB | v6, `alphafold.ebi.ac.uk/files/AF-<id>-F1-model_v6.cif` | ~337 MB | CC BY 4.0 |
| Vectores ProtT5 | 2026_04, `ftp.uniprot.org`, `embeddings/UP000005640_9606/per-protein.h5` | 50 MB | CC BY 4.0 |
| ChEBI | 258, `ftp.ebi.ac.uk/pub/databases/chebi/flat_files/` | sin medir | CC BY 4.0 |
| ENZYME y Gene Ontology | 2026_04, `ftp.uniprot.org`, carpeta `rdf/`; anotaciones en `current.geneontology.org` | sin medir | CC BY 4.0 |
| NCBI Gene | `ftp.ncbi.nlm.nih.gov/gene/DATA/gene_summary.gz` | sin medir | Dominio público, salvo las filas de OMIM |
| Orphadata y ClinGen | Productos 1 y 6; validez gen–enfermedad | sin medir | CC BY 4.0 y CC0, por confirmar |
| Rhea, MetaNetX y Reactome | Respuestas guardadas con fecha y SHA-256 | sin medir | CC BY 4.0; Reactome, CC0 |
| PDB | 6N1K y 6HYC | pequeño | CC0 |
| Ya en disco | Human Protein Atlas 26 (`raw/HPA_v26`), Human-GEM 2.1.1 (`raw/Human-GEM`), eQuilibrator (base reducida, 59 MB) | — | CC BY 4.0; MIT |

`pyg-lib` 0.10.0 se instala desde `https://data.pyg.org/whl/torch-2.12.0+cu130.html`.

## Anexo D. Código rescatado, en `prototypes/human_gem/`

Se ejecuta con `poc/.venv/bin/python`. Es código de prueba, denso y sin pulir: sirve para portar y para comparar.

| Archivo | Contenido |
|---|---|
| `lab.py` | Biblioteca que funciona: carga, correcciones, hígado, personas, núcleo y bucles. Arranca en 20 s |
| `prep_fixed.py` | Preparación, prueba exacta y muestreador corregidos: `prep`, `exact_clean`, `prove` y `sample3` |
| `prep_fixed_tests.py` | Sus pruebas de aceptación (`acceptance`, unos 9 minutos con 3 hilos) y el billar de contraste |
| `demo.py` | Carga los dos anteriores y muestrea una persona: `demo.py healthy`, `demo.py pku 11`. Cerca de 1 minuto |
| `checks.py` | Las pruebas de la instancia: conversiones, funciones, errores congénitos y las 40 personas |
| `hepg2.py` | Célula HepG2 |
| `billiard_cpu.py`, `billiard_gpu.py` | Muestreador de contraste |
| `graph_core.py`, `graph_compounds.py`, `graph_proteins.py`, `graph_thermo.py`, `graph_descriptions.py`, `graph_flux.py`, `graph_formats.py` | Las piezas del grafo |
| `graph_bundle.py` | Une las piezas y corrige sus fallos. Es una copia retecleada: lo primero es pasarle su propia prueba, `check()` |
| `curation.py`, `liver_physiology.py`, `loops.py`, `liver_network.py` | Código completo de cada agente, para consulta |
