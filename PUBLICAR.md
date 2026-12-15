# Publicar el código

1. Revisa la autoría y los permisos de distribución de los archivos históricos. El paquete no asigna una licencia. Elige una antes de autorizar la reutilización por terceros.
2. En la copia del escritorio ya se ha creado el repositorio local. Antes de enviar, confirma que la raíz es esta carpeta, que la identidad del commit es la deseada y que origin apunta a la cuenta correcta.

```sh
cd "$HOME/Desktop/SPECULUM-codigo" || exit
git rev-parse --show-toplevel
git log -1 --format="%h %an <%ae>"
git remote get-url origin
git status --short
python3 -m unittest -v
```

3. Si usas GitHub CLI, comprueba la sesión con `gh auth status`. Si hace falta, usa `gh auth login --hostname github.com --git-protocol https --web` y `gh auth setup-git`. Para enviar al repositorio vacío de AntonioNog, ejecuta este bloque desde la carpeta anterior.

```sh
test "$(git rev-parse --show-toplevel)" = "$HOME/Desktop/SPECULUM-codigo" &&
test "$(git remote get-url origin)" = "https://github.com/AntonioNog/SPECULUM.git" &&
git push -u origin main
```

Si el repositorio remoto ya tiene historial, no fuerces el envío. Integra los archivos en una rama de una copia del repositorio existente. No subas credenciales ni tokens. Revisa la ejecución de Actions tras publicar. Para una referencia científica estable, cita el enlace al commit verificado y conserva los registros de resultados de esa versión.
