## CALENDF 2010

The ENDF-6 preprocessing codes (CALENDF) are a collection of 12 module codes,
which are designed to convert nuclear observables and ENDF-6 formatted data from
their original form and format to forms and formats in which the data can be used in
application codes.

Features of the codes:
- ENDF-6 formatted data include pointwise, groupwise, effective
  cross-sections, probability tables, resonance, transmission parameters
- The codes run on Linux, MacOS and Windows.
- CALENDF is ENDF-6 tested and completely Fortran compatible.

**Citation**

This computer code package should be cited as follows:

```
J.-Ch. Sublet, P. Ribon and M. Coste-Delclaux, "CALENDF-2010 User Manual", report CEA-R-6277, September, 2011
```

**Relation to the CALENDF code provided on the NEA website:**

This repository is modern, open source implementation to the OECD NEA CPS distribution [NEA-1278
CALENDF-2010] [https://www.oecd-nea.org/tools/abstract/detail/nea-1278/]
package and contains the source files of the CALENDF 2010 codes.
If you do not want to compile the codes yourself or are unsuccessful using the
instructions provided below, you find executables
for MacOS in /bin_system. Use the command otool -L xcalendf to display the internal library
paths. 

The file CALENDF2010/source/Makefile can be amended to suit your local environment. The defaut setting use *GNU Fortran*

### Installation

These installation instructions have been tested on Linux and MacOS.
Assuming that *git*, *GNU make*, *GNU Fortran* or *Intel OneApi* or *Flang* or *Nag Fortran*,
and *Xlib* (libX11) XQuartz X.Org are installed on your system, 
run the following commands from your command line:
```
    git clone https://github.com/jchsublet/CALENDF2010.git
    cd CALENDF2010/source
    make >& Makeliste_your_system
    
    make [all|install|clean]
```

If successful, the executables will be available in `CALENDF2010/bin`.

Verify the installation by changing into the directory `QAcal`.
There run the command
```
    ./Runtest >& Runtest.res
    
```
At the very end of the execution, Runtest.res should only be empty or populated with exceptions

Finally, after successful verification, you could move the executable to
a place of your liking. Under Linux `/usr/local/bin` is usually
a good place.


### Supplementary material

Further documents, presentations and reports are accessible in `CALENDF2010/Docs`

### Legal note

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS OR IAEA BE LIABLE
FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT,
TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE 
OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.
