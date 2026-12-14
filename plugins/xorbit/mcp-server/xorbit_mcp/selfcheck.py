"""Start the server the way an MCP client does and make one real call."""
from __future__ import annotations

import asyncio
import os
import sys

from mcp import Client, StdioServerParameters


async def check() -> None:
    parameters = StdioServerParameters(command=sys.executable, args=["-m", "xorbit_mcp"], env=dict(os.environ))
    async with Client(parameters) as client:
        tools = sorted(tool.name for tool in (await client.list_tools()).tools)
        info = await client.call_tool("image_info", {})
        if info.is_error:
            raise SystemExit(f"image_info failed: {info.content}")
        image = info.structured_content["image"]
        print(f"MCP server ok: {len(tools)} tools; image {image.get('name')} {image.get('version')}; profile {info.structured_content['profile']}")


def main() -> None:
    asyncio.run(check())
