#!/bin/bash

# Usage: plink2_args_dir.sh {build dir} {new dir} [default args...]
#   e.g. plink2_args_dir.sh ../build_dynamic tmp_bin "--threads 1" --randmem
#
# Fills {new dir} with links to the executables in the build directory, except
# that plink2 is replaced with a script that adds the given default arguments
# to every command.  A default flag is left out, along with its parameters,
# when the command already contains the same flag: plink2 doesn't allow flags
# to be repeated, and the test usually needs its own value.
#
# "--threads 1" and --threads 1 are equivalent.  Parameters can't contain
# spaces.
#
# If {new dir} already exists, it must be empty or have been created by this
# script.  In the latter case, its previous contents are removed.

set -eo pipefail

if [[ $# -lt 2 ]]; then
    echo "Usage: plink2_args_dir.sh {build dir} {new dir} [default args...]" >&2
    exit 1
fi
src=$(cd "$1" && pwd)
dst=$2
shift 2

# Each entry of flags is a flag, followed by its parameters.
flags=()
for arg in "$@"; do
    read -r -a words <<< "$arg"
    for word in "${words[@]}"; do
        # Negative numbers are parameters.
        if [[ "$word" =~ ^--?[A-Za-z] ]]; then
            flags+=("$word")
        elif [[ ${#flags[@]} -eq 0 ]]; then
            echo "Error: Default plink2 arguments must start with a flag ('$word' isn't one)." >&2
            exit 1
        else
            flags[${#flags[@]}-1]+=" $word"
        fi
    done
done

marker=.created_by_plink2_args_dir
if [[ "$src" -ef "$dst" ]]; then
    echo "Error: $dst is the build directory." >&2
    exit 1
fi
if [[ -e "$dst/$marker" ]]; then
    # Don't leave links to a previous build's executables.
    find "$dst/" -mindepth 1 -maxdepth 1 -type l -exec rm {} +
    rm -f "$dst/plink2"
elif [[ -e "$dst" && ( ! -d "$dst" || -n "$(ls -A "$dst")" ) ]]; then
    echo "Error: $dst already exists, and wasn't created by plink2_args_dir.sh." >&2
    exit 1
fi
mkdir -p "$dst"
touch "$dst/$marker"
for f in "$src"/*; do
    if [[ -f "$f" && -x "$f" && "${f##*/}" != plink2 ]]; then
        ln -s "$f" "$dst/"
    fi
done
{
    printf '#!/bin/bash\ndefaults=('
    if [[ ${#flags[@]} -ne 0 ]]; then
        printf ' %q' "${flags[@]}"
    fi
    printf ' )\nplink2=%q\n' "$src/plink2"
    cat <<'EOS'
case "$1" in
    # These can't be combined with other flags.
    --zst-decompress|--zd|--version|--help|-h|"") exec "$plink2" "$@" ;;
esac
extra=()
for d in "${defaults[@]}"; do
    read -r -a words <<< "$d"
    for arg in "$@"; do
        if [[ "$arg" == "${words[0]}" ]]; then
            continue 2
        fi
    done
    extra+=("${words[@]}")
done
exec "$plink2" "$@" "${extra[@]}"
EOS
} > "$dst/plink2"
chmod +x "$dst/plink2"
