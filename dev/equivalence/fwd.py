## Minimal TCP forwarder: 127.0.0.1:<lport> -> <rhost>:<rport> for each pair. Test harness only.
import asyncio, sys
async def pipe(r, w):
    try:
        while (d := await r.read(65536)): w.write(d); await w.drain()
    except Exception: pass
    finally: w.close()
def handler(rh, rp):
    async def h(cr, cw):
        try: sr, sw = await asyncio.open_connection(rh, rp)
        except Exception: cw.close(); return
        await asyncio.gather(pipe(cr, sw), pipe(sr, cw))
    return h
async def main():
    rh, rp = sys.argv[1], int(sys.argv[2])
    srv = [await asyncio.start_server(handler(rh, rp), "127.0.0.1", int(p)) for p in sys.argv[3:]]
    print("forwarding", sys.argv[3:], "->", rh, rp, flush=True)
    await asyncio.gather(*(s.serve_forever() for s in srv))
asyncio.run(main())
