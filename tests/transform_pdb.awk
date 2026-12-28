# Rewrites the coordinate columns of a PDB file.
#
#   -v mode=translate -v dx=100     add dx to every x
#   -v mode=rotz90                  rotate 90 degrees about z: (x, y) -> (-y, x)
#
# Coordinates are written back into columns 31-54 as %8.3f, the PDB's own format, so
# the output is a valid record and no other column moves.
/^ATOM  |^HETATM/ {
    x = substr($0, 31, 8) + 0
    y = substr($0, 39, 8) + 0
    z = substr($0, 47, 8) + 0

    if (mode == "translate") {
        x = x + dx
    } else if (mode == "rotz90") {
        nx = -y; ny = x
        x = nx; y = ny
    }

    printf "%s%8.3f%8.3f%8.3f%s\n", substr($0, 1, 30), x, y, z, substr($0, 55)
    next
}
{ print }
