p='prime3.html'; s=open(p).read()
def rep(old,new):
    global s
    assert s.count(old)==1,(s.count(old),old[:70]); s=s.replace(old,new)
rep('''      <option value="printer">3. The gears print a tape</option>
      <option value="square">4. Square jumps</option>
      <option value="accel">5. Accelerating wheels</option>
      <option value="slip">6. Slipping wheels</option>
      <option value="pattern">7. Pattern machine (choose what it finds)</option>
      <option value="fib">8. Fibonacci wheels</option>
      <option value="double">9. Doubling wheels</option>
      <option value="flip">10. Back and forth (reverse at every prime tick)</option>
      <option value="finder">11. Mersenne finder (prime wheels, then wheels that fit)</option>
      <option value="pascal">12. Pascal's wheel (one wheel decides)</option>''','''      <option value="accel">3. Accelerating wheels</option>
      <option value="slip">4. Slipping wheels</option>
      <option value="pattern">5. Pattern machine (choose what it finds)</option>
      <option value="fib">6. Fibonacci wheels</option>
      <option value="double">7. Doubling wheels</option>
      <option value="flip">8. Back and forth (reverse at every prime tick)</option>
      <option value="finder">9. Mersenne finder (prime wheels, then wheels that fit)</option>
      <option value="pascal">10. Pascal's wheel (one wheel decides)</option>''')
open(p,'w').write(s); print('ok')
