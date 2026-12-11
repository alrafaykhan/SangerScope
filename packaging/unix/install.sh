#!/bin/sh
# SangerScope installer for macOS and Linux.
#
#   curl -LsSf https://raw.githubusercontent.com/alrafaykhan/SangerScope/master/packaging/unix/install.sh | sh
#
# Installs SangerScope for the current user (no administrator rights needed):
#   macOS: ~/Library/Application Support/SangerScope, and SangerScope.app in ~/Applications
#   Linux: ~/.local/share/sangerscope, a menu entry and the command sangerscope-app in ~/.local/bin
# Python 3.11 or newer is used if present; otherwise a private copy is installed with uv (astral.sh).
# Run the same command again to update. To remove SangerScope, delete the folder above and the shortcut.
set -eu

REPO="alrafaykhan/SangerScope"
BRANCH="${SANGERSCOPE_BRANCH:-master}"

case "$(uname -s)" in
    Darwin) OS=mac; BASE="$HOME/Library/Application Support/SangerScope" ;;
    Linux) OS=linux; BASE="${XDG_DATA_HOME:-$HOME/.local/share}/sangerscope" ;;
    *) echo "This installer is for macOS and Linux. On Windows use SangerScope-Setup.exe." >&2; exit 1 ;;
esac
command -v curl >/dev/null 2>&1 || { echo "curl is needed to install SangerScope." >&2; exit 1; }
mkdir -p "$BASE"

echo "Downloading SangerScope ($BRANCH)..."
TMP="$(mktemp -d)"
trap 'rm -rf "$TMP"' EXIT
if [ -n "${SANGERSCOPE_TARBALL:-}" ]; then  # a local source archive, for testing
    cp "$SANGERSCOPE_TARBALL" "$TMP/src.tar.gz"
else
    curl -LsSf "https://codeload.github.com/$REPO/tar.gz/refs/heads/$BRANCH" -o "$TMP/src.tar.gz"
fi
mkdir -p "$TMP/src"
tar -xzf "$TMP/src.tar.gz" -C "$TMP/src" --strip-components=1
rm -rf "$BASE/src"
mv "$TMP/src" "$BASE/src"

PYTHON=""
for candidate in python3.13 python3.12 python3.11 python3; do
    if command -v "$candidate" >/dev/null 2>&1 && \
        "$candidate" -c 'import sys, venv, ensurepip; sys.exit(0 if sys.version_info >= (3, 11) else 1)' 2>/dev/null; then
        PYTHON="$(command -v "$candidate")"
        break
    fi
done

rm -rf "$BASE/venv"
if [ -n "$PYTHON" ]; then
    echo "Installing with $PYTHON..."
    "$PYTHON" -m venv "$BASE/venv"
    "$BASE/venv/bin/python" -m pip install --quiet --upgrade pip
    "$BASE/venv/bin/python" -m pip install --quiet "$BASE/src"
else
    echo "Python 3.11 or newer was not found; installing a private copy with uv (astral.sh)..."
    curl -LsSf https://astral.sh/uv/install.sh | env UV_INSTALL_DIR="$BASE/uv" INSTALLER_NO_MODIFY_PATH=1 sh >/dev/null
    UV="$BASE/uv/uv"
    "$UV" venv --quiet --python 3.12 "$BASE/venv"
    "$UV" pip install --quiet --python "$BASE/venv/bin/python" "$BASE/src"
fi
"$BASE/venv/bin/sangerscope" --version

LAUNCHER="$BASE/sangerscope-app"
cat > "$LAUNCHER" <<EOF
#!/bin/sh
# Starts SangerScope in the browser. Keep this window open while you work; close it to stop.
export SANGERSCOPE_REFERENCE_DIR="$BASE/src/reference"
exec "$BASE/venv/bin/sangerscope" app "\$@"
EOF
chmod +x "$LAUNCHER"
ICON="$BASE/src/sangerscope/assets/icon.png"

if [ "$OS" = linux ]; then
    mkdir -p "$HOME/.local/bin" "${XDG_DATA_HOME:-$HOME/.local/share}/applications"
    ln -sf "$LAUNCHER" "$HOME/.local/bin/sangerscope-app"
    cat > "${XDG_DATA_HOME:-$HOME/.local/share}/applications/sangerscope.desktop" <<EOF
[Desktop Entry]
Type=Application
Name=SangerScope
Comment=Sanger sequencing variant analysis
Exec="$LAUNCHER"
Icon=$ICON
Terminal=true
Categories=Science;Biology;
EOF
    echo
    echo "SangerScope is installed. Start it from the application menu, or with: sangerscope-app"
    case ":$PATH:" in *":$HOME/.local/bin:"*) ;; *) echo "(Add ~/.local/bin to your PATH to use sangerscope-app in a terminal.)" ;; esac
else
    APP="$HOME/Applications/SangerScope.app"
    rm -rf "$APP"
    mkdir -p "$APP/Contents/MacOS" "$APP/Contents/Resources"
    cat > "$APP/Contents/MacOS/SangerScope" <<EOF
#!/bin/sh
# Opens a Terminal window that runs SangerScope (close that window to stop it).
osascript -e 'tell application "Terminal" to activate' -e 'tell application "Terminal" to do script "\\"$LAUNCHER\\""'
EOF
    chmod +x "$APP/Contents/MacOS/SangerScope"
    ICON_ENTRY=""
    if command -v sips >/dev/null 2>&1 && command -v iconutil >/dev/null 2>&1; then
        SET="$TMP/SangerScope.iconset"
        mkdir -p "$SET"
        for size in 16 32 128 256 512; do
            sips -z $size $size "$ICON" --out "$SET/icon_${size}x${size}.png" >/dev/null 2>&1 || true
            double=$((size * 2))
            sips -z $double $double "$ICON" --out "$SET/icon_${size}x${size}@2x.png" >/dev/null 2>&1 || true
        done
        if iconutil -c icns "$SET" -o "$APP/Contents/Resources/SangerScope.icns" 2>/dev/null; then
            ICON_ENTRY="<key>CFBundleIconFile</key><string>SangerScope</string>"
        fi
    fi
    cat > "$APP/Contents/Info.plist" <<EOF
<?xml version="1.0" encoding="UTF-8"?>
<!DOCTYPE plist PUBLIC "-//Apple//DTD PLIST 1.0//EN" "http://www.apple.com/DTDs/PropertyList-1.0.dtd">
<plist version="1.0"><dict>
<key>CFBundleName</key><string>SangerScope</string>
<key>CFBundleIdentifier</key><string>io.github.alrafaykhan.sangerscope</string>
<key>CFBundleExecutable</key><string>SangerScope</string>
<key>CFBundlePackageType</key><string>APPL</string>
$ICON_ENTRY
</dict></plist>
EOF
    echo
    echo "SangerScope is installed: open SangerScope in your Applications folder (~/Applications),"
    echo "or run \"$LAUNCHER\" in a terminal."
fi
