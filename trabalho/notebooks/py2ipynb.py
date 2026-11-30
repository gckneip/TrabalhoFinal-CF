"""Converte um script no formato 'percent' (# %% / # %% [markdown]) em notebook Jupyter (.ipynb)."""
import json, sys, re

def converter(origem, destino):
    celulas, tipo, buf = [], None, []
    def fechar():
        if tipo is None:
            return
        linhas = buf[:]
        while linhas and not linhas[-1].strip():
            linhas.pop()
        if tipo == "markdown":
            linhas = [re.sub(r"^# ?", "", l) for l in linhas]
        fonte = [l + "\n" for l in linhas]
        if fonte:
            fonte[-1] = fonte[-1].rstrip("\n")
        cel = {"cell_type": tipo, "metadata": {}, "source": fonte}
        if tipo == "code":
            cel.update({"execution_count": None, "outputs": []})
        celulas.append(cel)
    for linha in open(origem, encoding="utf-8").read().split("\n"):
        if linha.startswith("# %%"):
            fechar()
            tipo, buf = ("markdown" if "[markdown]" in linha else "code"), []
        else:
            buf.append(linha)
    fechar()
    nb = {"cells": celulas, "metadata": {"kernelspec": {"display_name": "Python 3", "language": "python", "name": "python3"},
                                         "language_info": {"name": "python"}},
          "nbformat": 4, "nbformat_minor": 5}
    json.dump(nb, open(destino, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    print(f"{destino}: {len(celulas)} células")

if __name__ == "__main__":
    converter(sys.argv[1], sys.argv[2])
