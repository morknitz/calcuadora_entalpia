import re
import sys
from dataclasses import dataclass
from fractions import Fraction

SUB = str.maketrans("0123456789", "₀₁₂₃₄₅₆₇₈₉")
DESUB = str.maketrans("₀₁₂₃₄₅₆₇₈₉", "0123456789")


def formato_formula(formula: str) -> str:
    return re.sub(r"(?<=[A-Za-z\)])\d+", lambda m: m.group().translate(SUB), formula)


def fmt_num(x: Fraction) -> str:
    return str(x.numerator) if x.denominator == 1 else f"{x.numerator}/{x.denominator}"


def fmt_lado(lado: dict[str, Fraction]) -> str:
    partes = []
    for esp, coef in lado.items():
        if coef == 0:
            continue
        f_esp = formato_formula(esp)
        partes.append(f_esp if coef == 1 else f"{fmt_num(coef)} {f_esp}")
    return " + ".join(partes) if partes else "0"


@dataclass
class Reaccion:
    reactivos: dict[str, Fraction]
    productos: dict[str, Fraction]
    dh: Fraction | None = None

    def escalar(self, factor: Fraction) -> "Reaccion":
        if factor < 0:
            r, p = self.productos, self.reactivos
        else:
            r, p = self.reactivos, self.productos
        mag = abs(factor)
        nuevo_dh = None if self.dh is None else self.dh * factor
        return Reaccion(
            {e: c * mag for e, c in r.items() if c * mag != 0},
            {e: c * mag for e, c in p.items() if c * mag != 0},
            nuevo_dh,
        )

    def texto(self, con_dh: bool = False) -> str:
        base = f"{fmt_lado(self.reactivos)} → {fmt_lado(self.productos)}"
        if con_dh and self.dh is not None:
            return f"{base} : ΔH = {fmt_num(self.dh)} [kJ]"
        return base


def parse_lado(texto: str) -> dict[str, Fraction]:
    lado: dict[str, Fraction] = {}
    for trozo in re.split(r"\s*\+\s*", texto.strip()):
        if not trozo:
            continue
        m = re.match(r"^(\d+(?:[./]\d+)?)?\s*([A-Za-z][A-Za-z0-9()]*)$", trozo.strip())
        if not m:
            raise ValueError(f"Termino no valido: '{trozo}'")
        coef = Fraction(m.group(1)) if m.group(1) else Fraction(1)
        esp = m.group(2)
        lado[esp] = lado.get(esp, Fraction(0)) + coef
    if not lado:
        raise ValueError("Faltan sustancias en un lado de la ecuación")
    return lado


def parse_reaccion(linea: str, pedir_dh: bool = False) -> Reaccion:
    limpia = linea.translate(DESUB).replace("−", "-").replace("–", "-").strip()
    if limpia.lower() in ("salir", "exit"):
        sys.exit(0)

    dh: Fraction | None = None
    if ";" in limpia:
        eq_str, dh_str = limpia.split(";", 1)
        dh_limpio = re.sub(r"^(?:Δ|d)?h\s*=?\s*", "", dh_str.strip(), flags=re.I)
        dh_limpio = re.sub(r"\s*\[?kj(?:/mol)?\]?\s*$", "", dh_limpio, flags=re.I).replace(",", ".")
        try:
            dh = Fraction(dh_limpio)
        except (ValueError, ZeroDivisionError):
            raise ValueError(f"ΔH no valida en '{dh_str.strip()}'.")
    else:
        eq_str = limpia

    if pedir_dh and dh is None:
        raise ValueError("Escribe la entalpia despues de ';', por ejemplo: H + Cl2 > HCl2 ; -340")

    lados = re.split(r"\s*(?:->|=>|→|>|=)\s*", eq_str.strip())
    if len(lados) != 2:
        raise ValueError("Separa reactivos y productos con '>' o '->'")

    return Reaccion(
        reactivos=parse_lado(lados[0]),
        productos=parse_lado(lados[1]),
        dh=dh,
    )


def ajustar_como_libreta(objetivo: Reaccion, eq1: Reaccion, eq2: Reaccion):
    # 1. Buscar especie intermedia que aparezca en eq1 y eq2 pero no en el objetivo
    intermedios = [
        esp
        for esp in set(eq1.reactivos) | set(eq1.productos)
        if (esp in eq2.reactivos or esp in eq2.productos)
        and esp not in objetivo.reactivos
        and esp not in objetivo.productos
    ]

    # Si no hay intermedio exclusivo, usar la primera especie en común entre eq1 y eq2
    if not intermedios:
        intermedios = [
            esp for esp in set(eq1.reactivos) | set(eq1.productos) if esp in eq2.reactivos or esp in eq2.productos
        ]

    f1 = Fraction(1)
    f2 = Fraction(1)

    if intermedios:
        inter = intermedios[0]
        # Determinar signo/cantidad de inter en eq1 y eq2
        c1_prod = eq1.productos.get(inter, Fraction(0))
        c1_reac = eq1.reactivos.get(inter, Fraction(0))
        c2_prod = eq2.productos.get(inter, Fraction(0))
        c2_reac = eq2.reactivos.get(inter, Fraction(0))

        # Si el objetivo pide una especie exclusiva de eq1 o eq2, fijamos primero ese factor
        fijado = False
        for esp, meta in objetivo.reactivos.items():
            if esp in eq1.reactivos and esp not in eq2.reactivos and esp not in eq2.productos:
                f1 = meta / eq1.reactivos[esp]
                fijado = True
                break
            if esp in eq1.productos and esp not in eq2.reactivos and esp not in eq2.productos:
                f1 = -(meta / eq1.productos[esp])
                fijado = True
                break
            if esp in eq2.reactivos and esp not in eq1.reactivos and esp not in eq1.productos:
                f2 = meta / eq2.reactivos[esp]
                fijado = True
                break
            if esp in eq2.productos and esp not in eq1.reactivos and esp not in eq1.productos:
                f2 = -(meta / eq2.productos[esp])
                fijado = True
                break

        if not fijado:
            for esp, meta in objetivo.productos.items():
                if esp in eq1.productos and esp not in eq2.reactivos and esp not in eq2.productos:
                    f1 = meta / eq1.productos[esp]
                    fijado = True
                    break
                if esp in eq1.reactivos and esp not in eq2.reactivos and esp not in eq2.productos:
                    f1 = -(meta / eq1.reactivos[esp])
                    fijado = True
                    break
                if esp in eq2.productos and esp not in eq1.reactivos and esp not in eq1.productos:
                    f2 = meta / eq2.productos[esp]
                    fijado = True
                    break
                if esp in eq2.reactivos and esp not in eq1.reactivos and esp not in eq1.productos:
                    f2 = -(meta / eq2.reactivos[esp])
                    fijado = True
                    break

        r1_tmp = eq1.escalar(f1)
        r2_tmp = eq2.escalar(f2)

        # Ajustar f2 para cancelar el intermedio producido/consumido por r1_tmp
        neto1 = r1_tmp.productos.get(inter, Fraction(0)) - r1_tmp.reactivos.get(inter, Fraction(0))
        if neto1 != 0:
            # En r2_tmp, si neto1 > 0 (inter está en productos de r1), queremos inter en reactivos de r2
            if neto1 > 0:
                if eq2.reactivos.get(inter, Fraction(0)) != 0:
                    f2 = neto1 / eq2.reactivos[inter]
                elif eq2.productos.get(inter, Fraction(0)) != 0:
                    f2 = -(neto1 / eq2.productos[inter])
            else:
                # neto1 < 0 (inter está en reactivos de r1), queremos inter en productos de r2
                necesario = abs(neto1)
                if eq2.productos.get(inter, Fraction(0)) != 0:
                    f2 = necesario / eq2.productos[inter]
                elif eq2.reactivos.get(inter, Fraction(0)) != 0:
                    f2 = -(necesario / eq2.reactivos[inter])

    r1 = eq1.escalar(f1)
    r2 = eq2.escalar(f2)

    # Sumar reactivos y productos, y cancelar especies iguales en ambos lados
    tot_r: dict[str, Fraction] = {}
    tot_p: dict[str, Fraction] = {}
    for r in (r1, r2):
        for e, c in r.reactivos.items():
            tot_r[e] = tot_r.get(e, Fraction(0)) + c
        for e, c in r.productos.items():
            tot_p[e] = tot_p.get(e, Fraction(0)) + c

    neto_r: dict[str, Fraction] = {}
    neto_p: dict[str, Fraction] = {}
    for e in set(tot_r) | set(tot_p):
        diff = tot_p.get(e, Fraction(0)) - tot_r.get(e, Fraction(0))
        if diff > 0:
            neto_p[e] = diff
        elif diff < 0:
            neto_r[e] = abs(diff)

    dh_total = (r1.dh or Fraction(0)) + (r2.dh or Fraction(0))
    return f1, f2, r1, r2, neto_r, neto_p, dh_total


def mostrar_todo(objetivo, eq1, eq2, f1, f2, r1, r2, neto_r, neto_p, dh_total):
    print("\n" + "-" * 65)
    print("RESOLVEDOR DE ENTALPIA(LEY DE HESS)")
    print("-" * 65)

    print("\nPaso 1. Ecuación objetivo y ecuaciones conocidas:")
    print(f"  - Ecuacion a obtener (objetivo): {objetivo.texto()}")
    print(f"  - Ecuacion conocida (1):         {eq1.texto(con_dh=True)}")
    print(f"  - Ecuacion conocida (2):         {eq2.texto(con_dh=True)}")

    print("\nPaso 2. Ajuste de cada ecuacion (multiplicar o voltear):")
    for idx, (f, orig, aj) in enumerate([(f1, eq1, r1), (f2, eq2, r2)], 1):
        dh_orig = orig.dh if orig.dh is not None else Fraction(0)
        dh_aj = aj.dh if aj.dh is not None else Fraction(0)
        if f < 0:
            print(
                f"  - Ecuacion ({idx}): se VOLTEA de izquierda a derecha y se multiplica por {fmt_num(abs(f))}. "
                f"Al voltearla, cambia el signo de ΔH: ({fmt_num(dh_orig)}) × ({fmt_num(f)}) = {fmt_num(dh_aj)} [kJ]."
            )
            print(f"    Queda: {aj.texto(con_dh=True)}")
        elif f != 1:
            print(
                f"  - Ecuacion ({idx}): se MULTIPLICA por {fmt_num(f)} (coeficientes y ΔH): "
                f"({fmt_num(dh_orig)}) × {fmt_num(f)} = {fmt_num(dh_aj)} [kJ]."
            )
            print(f"    Queda: {aj.texto(con_dh=True)}")
        else:
            print(f"  - Ecuacion ({idx}): se DEJA IGUAL (factor = 1), ΔH se mantiene en {fmt_num(dh_aj)} [kJ].")
            print(f"    Queda: {aj.texto(con_dh=True)}")

    tot_r: dict[str, Fraction] = {}
    tot_p: dict[str, Fraction] = {}
    for r in (r1, r2):
        for e, c in r.reactivos.items():
            tot_r[e] = tot_r.get(e, Fraction(0)) + c
        for e, c in r.productos.items():
            tot_p[e] = tot_p.get(e, Fraction(0)) + c

    print("\nPaso 3. Suma de reactivos y productos antes de cancelar:")
    print(f"  - Reactivos sumados: {fmt_lado(tot_r)}")
    print(f"  - Productos sumados: {fmt_lado(tot_p)}")
    print(f"  + {r1.texto(con_dh=True)}")
    print(f"  + {r2.texto(con_dh=True)}")

    print("\nPaso 4. Cancelacion de sustancias repetidas en ambos lados:")
    cancelaciones = []
    for e in sorted(set(tot_r) | set(tot_p)):
        cr = tot_r.get(e, Fraction(0))
        cp = tot_p.get(e, Fraction(0))
        canc = min(cr, cp)
        if canc > 0:
            f_esp = formato_formula(e)
            if cr == cp:
                cancelaciones.append(
                    f"  - {fmt_num(canc)} {f_esp} aparece igual en reactivos y productos y se elimina por completo."
                )
            else:
                lado_mayor = "reactivos" if cr > cp else "productos"
                restante = abs(cr - cp)
                cancelaciones.append(
                    f"  - De {f_esp} se cancelan {fmt_num(canc)} entre ambos lados; "
                    f"quedan {fmt_num(restante)} {f_esp} en {lado_mayor}."
                )
    if cancelaciones:
        for linea in cancelaciones:
            print(linea)
    else:
        print("  - No hay sustancias repetidas en ambos lados para cancelar.")

    dh1 = r1.dh if r1.dh is not None else Fraction(0)
    dh2 = r2.dh if r2.dh is not None else Fraction(0)
    print("\nPaso 5. Cálculo de la entalpía total y comparación con el objetivo:")
    print(f"  - ΔH total = ({fmt_num(dh1)}) + ({fmt_num(dh2)}) = {fmt_num(dh_total)} [kJ]")
    print(f"  - Ecuacion resultante: {fmt_lado(neto_r)} → {fmt_lado(neto_p)} : ΔH = {fmt_num(dh_total)} [kJ]")

    if neto_r == objetivo.reactivos and neto_p == objetivo.productos:
        print("  - Coincide exactamente con la ecuacion objetivo")
    else:
        print("  - Nota: la ecuación resultante difiere de la ecuacion objetivo escrita:")
        print(f"      Resultante: {fmt_lado(neto_r)} → {fmt_lado(neto_p)}")
        print(f"      Objetivo:   {objetivo.texto()}")


def pedir_dos_conocidas() -> list[Reaccion]:
    conocidas: list[Reaccion] = []
    for i in (1, 2):
        while True:
            try:
                linea = input(f"Ecuacion conocida {i} (con ; ΔH): ")
                conocidas.append(parse_reaccion(linea, pedir_dh=True))
                break
            except ValueError as err:
                print(f"Error: {err}")
    return conocidas


def main():
    # Ejemplo ajustado tal como se calcula en la libreta (-870 kJ)
    ej_obj = parse_reaccion("2H + 3Cl2 > 2HCl3", pedir_dh=False)
    ej_con = [
        parse_reaccion("H + Cl2 > HCl2 ; -340", pedir_dh=True),
        parse_reaccion("2HCl3 > 2HCl2 + Cl2 ; 190", pedir_dh=True),
    ]

    while True:
        print("\n=== RESOLVEDOR DE ENTALPIA (LEY DE HESS) ===")
        print(f"Ejemplo objetivo: {ej_obj.texto()}")
        for e in ej_con:
            print(f"  Sabiendo: {e.texto(con_dh=True)}")

        if input("\nUsar este ejemplo? (s/n): ").strip().lower() in ("s", "si", "sí"):
            objetivo, conocidas = ej_obj, ej_con
        else:
            while True:
                try:
                    objetivo = parse_reaccion(input("Ecuacion a resolver (sin ΔH): "), pedir_dh=False)
                    objetivo.dh = None
                    break
                except ValueError as err:
                    print(f"Error: {err}")
            conocidas = pedir_dos_conocidas()

        f1, f2, r1, r2, neto_r, neto_p, dh_total = ajustar_como_libreta(
            objetivo, conocidas[0], conocidas[1]
        )
        mostrar_todo(objetivo, conocidas[0], conocidas[1], f1, f2, r1, r2, neto_r, neto_p, dh_total)

        if input("\n¿Resolver otro ejercicio? (s/n): ").strip().lower() not in ("s", "si", "sí"):
            print("Programa finalizado")
            break

if __name__ == "__main__":
    main()