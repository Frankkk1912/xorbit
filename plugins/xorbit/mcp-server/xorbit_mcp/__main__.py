import sys

if "--self-check" in sys.argv[1:]:
    from xorbit_mcp.selfcheck import main
else:
    from xorbit_mcp.server import main

main()
