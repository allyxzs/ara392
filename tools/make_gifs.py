#!/usr/bin/env python3
"""Gera assets/demo.gif e assets/print.png (820x460) da demo real.

Estilo: dial de rádio antigo de válvulas — madeira escura, janela do
dial em creme com escala de frequências e agulha vermelha em 392 kHz.
Cores chapadas, sem gradientes nem efeitos.
"""
import subprocess
import sys
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont

RAIZ = Path(__file__).resolve().parent.parent
LARG, ALT = 820, 460
MADEIRA = (91, 58, 34)
MADEIRA_CLARA = (110, 71, 41)
CREME = (243, 229, 195)
PAPEL = (247, 239, 219)
TINTA = (74, 50, 32)
VERMELHO = (165, 42, 30)
OURO = (201, 164, 92)


def fonte(tamanho, negrito=False):
    nomes = [
        "/usr/share/fonts/truetype/dejavu/DejaVuSerif-Bold.ttf" if negrito
        else "/usr/share/fonts/truetype/dejavu/DejaVuSerif.ttf",
        "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
    ]
    for nome in nomes:
        try:
            return ImageFont.truetype(nome, tamanho)
        except OSError:
            continue
    return ImageFont.load_default()


def dial(d):
    """Janela do dial com escala 150-450 kHz e agulha em 392."""
    d.rectangle([40, 26, LARG - 41, 104], fill=CREME, outline=(60, 38, 20),
                width=3)
    d.text((58, 38), "ONDAS LONGAS · kHz", font=fonte(14), fill=TINTA)
    d.text((LARG - 58, 38), "ARA 392", font=fonte(14), fill=TINTA,
           anchor="ra")
    x0, x1, y = 70, LARG - 70, 66
    d.line([x0, y, x1, y], fill=TINTA, width=2)
    for f in range(150, 451, 10):
        x = x0 + (f - 150) / 300 * (x1 - x0)
        altura = 14 if f % 50 == 0 else 8
        d.line([x, y, x, y + altura], fill=TINTA, width=1)
        if f % 50 == 0:
            d.text((x, y + 18), str(f), font=fonte(12), fill=TINTA,
                   anchor="ma")
    x392 = x0 + (392 - 150) / 300 * (x1 - x0)
    d.line([x392, 30, x392, 100], fill=VERMELHO, width=3)
    d.text((x392, 112), "392", font=fonte(14, negrito=True), fill=CREME,
           anchor="ma")


def quadro(linhas, destaque=None):
    img = Image.new("RGB", (LARG, ALT), MADEIRA)
    d = ImageDraw.Draw(img)
    d.rectangle([14, 14, LARG - 15, ALT - 15], outline=(60, 38, 20),
                width=3)
    dial(d)
    d.rectangle([40, 132, LARG - 41, ALT - 44], fill=PAPEL,
                outline=(60, 38, 20), width=2)
    y = 146
    for i, linha in enumerate(linhas):
        cor = VERMELHO if i == destaque else TINTA
        f = fonte(13, negrito=linha.isupper() and len(linha) > 12)
        d.text((58, y), linha[:94], font=f, fill=cor)
        y += 22
        if y > ALT - 66:
            break
    d.text((LARG // 2, ALT - 28), "ARA 392 · O impulso, sintonizado",
           font=fonte(14), fill=OURO, anchor="mm")
    return img


def main():
    demo = subprocess.run([str(RAIZ / "bin" / "ara392"), "demo"],
                          capture_output=True, text=True, check=True).stdout
    linhas = [l for l in demo.splitlines() if l.strip()]
    # print.png: primeira página (linhas iniciais da demo)
    quadro(linhas[:12]).save(RAIZ / "assets" / "print.png")
    # demo.gif: páginas revelando as seções, ~15 s no total
    paginas = [linhas[i:i + 12] for i in range(0, len(linhas), 12)]
    quadros = []
    for pagina in paginas:
        for corte in range(2, len(pagina) + 1, 2):
            quadros.append(quadro(pagina[:corte], destaque=corte - 1))
        quadros.append(quadro(pagina))
    duracao = max(300, 15000 // len(quadros))
    quadros[0].save(RAIZ / "assets" / "demo.gif", save_all=True,
                    append_images=quadros[1:], duration=duracao, loop=0)
    print(f"{len(quadros)} quadros, {duracao} ms cada, "
          f"total {len(quadros) * duracao / 1000:.1f} s")
    return 0


if __name__ == "__main__":
    sys.exit(main())
