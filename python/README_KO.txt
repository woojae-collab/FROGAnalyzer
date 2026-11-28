FROGAnalyzer - Python 버전 1.0.0
================================

FROG(frequency-resolved optical gating)으로 극초단 펄스를 분석하는
MATLAB 프로그램 FROGAnalyzer의 Python 버전입니다. MATLAB 없이
실행됩니다. 버전 1.0.0은 MATLAB 프로그램 v1.0.0과 같은 창을 갖고
같은 방식으로 계산합니다. 버전 번호는 같은 기능을 가진 MATLAB
프로그램의 번호를 따릅니다.

   1. 들어 있는 기능
   2. 설치(한 번만): Windows, macOS
   3. 데모 데이터로 시작하기
   4. 그래프에서 마우스 사용
   5. MATLAB 프로그램과 다른 점
   6. MATLAB 프로그램과 숫자가 달라질 수 있는 곳
   7. 확인한 방법
   8. 문제가 생겼을 때, 삭제, 다른 운영체제, 폴더


1. 들어 있는 기능
-----------------
  - Geometry: SHG, PG, TG(E1 또는 E3 지연, E2 지연), SD, THG,
    XFROG(SFG, DFG, polarization gate). XFROG 기준 펄스는 Gaussian
    값으로 입력하거나, 내보낸 field 파일을 불러옵니다.
  - Data 탭: trace 불러오기(첫 행과 첫 열이 축; delay는 fs, ps 또는
    stage 위치, 스펙트럼 축은 nm 또는 THz), 배경 제거, 자르기 범위.
    "Find trace"가 delay에 따라 변하는 신호의 파장 범위를 찾으므로
    170-900 nm처럼 기본파 산란광이 함께 찍힌 분광기 원본을 그대로
    불러와도 됩니다. raw 이미지에서 드래그하거나 두 번 클릭해서
    범위를 정할 수도 있습니다. 파장 범위 칸에는 실제로 쓰이는 범위가
    나옵니다. Grid 탭에서 grid의 주파수 창이 좁아지면 함께 좁아지고,
    창이 다시 넓어지면 설정했던 범위로 돌아옵니다. 선택 사항: 펄스의 측정 스펙트럼(dark
    level이 있는 원본도 됨)과 XFROG 기준 펄스.
  - Grid 탭: N x N Fourier grid(자르기 범위가 바뀔 때마다 데이터에서
    자동으로 정함), 자동 noise 임계값, noise filter(낮은 값의 median
    filter, Fourier low-pass filter, corner suppression; 기본은 모두
    꺼짐), 측정 스펙트럼을 이용한
    frequency-marginal 보정(SHG; marginal이 최댓값의 설정 비율(기본
    2 %)보다 큰 곳만 보정, 보정 계수는 1/x–x 사이(기본 x = 10)).
  - Retrieve 탭: COPRA(모든 geometry)와 PCGPA(SHG, PG, TG의 E1/E3
    지연, XFROG), multi-start, 시간 반전 결과에서 다시 시작(PG, TG,
    SD, THG), 측정 스펙트럼을 이용한 스펙트럼 고정, zero delay fit
    (PG, TG, SD, THG), 계산 과정 실시간 표시(retrieved trace, 차이,
    펄스, 스펙트럼, 수렴 곡선을 1초에 최대 20번), SHG 시간 방향 뒤집기,
    결과 내보내기(텍스트 파일 5개), 창 그림 저장(PNG 또는 PDF).
  - Simulator 탭: 시험 펄스(4차까지의 chirp, self-phase modulation,
    double pulse, noise). retrieval 뒤에는 실제 펄스가 점선으로
    그려지고 field 오차가 표에 나옵니다.
  - 그래프: TRSpecAnalyzer와 같은 마우스 zoom(휠; 오른쪽 버튼
    드래그로 사각형 확대; 확대된 그래프는 왼쪽 버튼 드래그로 이동;
    더블클릭으로 원래대로). Measured trace, retrieved trace, 차이는
    함께 확대됩니다. 오른쪽 클릭으로 그래프 그림을 복사하거나 저장할
    수 있습니다.


2. 설치(한 번만): Windows, macOS
--------------------------------
  Windows
  1. https://www.python.org/downloads/ 에서 Python 3.13(64-bit)을
     설치합니다. 설치 첫 화면에서 "Add python.exe to PATH"를
     체크하세요. (3.12도 됩니다.)
  2. install_windows.bat을 더블클릭합니다. 이 폴더 안에 .venv 폴더를
     만들고 패키지 세 개(numpy, matplotlib, PySide6)를 내려받습니다.
     인터넷이 필요하고 몇 분 걸립니다. 이 폴더 밖은 바뀌지 않습니다.
  3. run_windows.bat을 더블클릭합니다. 같이 열리는 검은 창은
     프로그램의 메시지를 보여 주며, 프로그램을 닫으면 닫힙니다.

  macOS
  1. https://www.python.org/downloads/ 에서 macOS용 Python 3.13을
     설치합니다.
  2. install_mac.command를 더블클릭합니다. macOS가 열기를 거부하면
     ("확인되지 않은 개발자"), 오른쪽 클릭 → 열기 → 확인을 한 번
     해 주세요.
  3. run_mac.command를 더블클릭합니다.

  터미널에서(Python 3.10 이상이면 어느 운영체제든):
     python -m pip install -r requirements.txt
     python -m froggui                 (프로그램)
     python -m froggui data.csv        (trace를 불러오며 시작)
     python -m froggui --selftest      (계산 부분 자체 시험)


3. 데모 데이터로 시작하기
-------------------------
  demo 폴더(matlab, python 폴더 옆)에 다음 파일이 있습니다.
    frog_shg_fullrange_demo.csv   chirp된 800 nm 펄스(TL 30 fs,
                                  GDD 300 fs^2, TOD 6000 fs^3)의 SHG-FROG
                                  trace를 분광기가 170-900 nm로 기록한
                                  형태. dark level, noise, 기본파 산란광,
                                  13.7 fs 어긋난 zero delay 포함
    pulse_spectrum_800nm_demo.csv 같은 펄스의 스펙트럼(200-1000 nm)
    frog_shg_800nm_demo.csv       SHG 영역만 잘라 둔 같은 종류의 trace
  1. Data 탭 "Load trace..."로 frog_shg_fullrange_demo.csv를 엽니다.
     상태 줄에 trace가 약 386-416 nm에 있다고 나오고, 파장 범위는 약
     370-432 nm가 됩니다. Grid 탭에는 N = 128, 중심 약 400.1 nm,
     zero delay 약 13.7 fs가 들어갑니다.
  2. Retrieve 탭 "Run". FROG error G는 1e-3 근처, 표의 GDD는
     +300 fs^2 근처입니다. -300 fs^2 근처로 나오면 "Reverse time (SHG
     twin)"을 누르세요. SHG-FROG는 시간 방향을 구분하지 못합니다.
  3. 선택: Data 탭 "Load spectrum..."으로 pulse_spectrum_800nm_demo.csv를
     엽니다. Grid 탭의 frequency-marginal 보정이 켜집니다. "Use the
     measured spectrum in the retrieval"을 켠 경우와 끈 경우로 각각
     다시 Run해 보세요.


4. 그래프에서 마우스 사용
-------------------------
  - raw 데이터 이미지(Data 탭): 위아래로 드래그하거나, 범위의 두
    끝을 차례로 클릭하면 파장 범위가 정해집니다. Esc로 취소합니다.
  - 나머지 그래프: 휠로 포인터 주위를 확대·축소하고(Shift: x축만,
    Ctrl: y축만), 오른쪽 버튼으로 드래그하면 사각형 영역을 확대하며,
    왼쪽 버튼으로 드래그하면 확대한 그래프를 옮깁니다. 더블클릭하면
    전체가 다시 보입니다.
  - 그래프에서 오른쪽 클릭: Copy picture, Save picture as...(PNG,
    PDF, SVG), Reset view, 마우스 사용 도움말.
  - Measured trace, retrieved trace, 차이는 함께 확대됩니다.


5. MATLAB 프로그램과 다른 점
----------------------------
  - 확대: MATLAB 프로그램에도 휠, 드래그 이동, 더블클릭, 오른쪽 클릭
    메뉴가 있지만, 사각형 확대와 세 trace의 연동 확대는 없습니다.
    대신 각 그래프의 축 툴바를 보이게 할 수 있습니다(오른쪽 클릭 >
    Show toolbar).
  - retrieval이 도는 동안 geometry와 Data, Grid, Simulator 탭은 잠기고
    Stop만 쓸 수 있습니다.
  - 내보낸 파일의 첫 줄에 "(Python)"이 붙습니다.


6. MATLAB 프로그램과 숫자가 달라질 수 있는 곳
---------------------------------------------
  알고리즘, 전처리, 우연에 의존하지 않는 모든 숫자는 같습니다. 자체
  시험은 그중 98개를 MATLAB의 FROGAnalyzer.selfTest와 같은 기준값으로
  확인합니다. 다른 것은 난수입니다: multi-start 초기 추정, COPRA의
  delay 처리 순서, 시뮬레이터의 noise. 그래서 같은 trace도 실행할
  때마다 조금씩 다른 field에서 끝납니다(MATLAB에서 두 번 실행해도
  마찬가지). 그 차이는 trace의 noise가 허용하는 정확도 안에 있습니다.


7. 확인한 방법
--------------
  - 자체 시험: python -m froggui --selftest (98개 항목).
  - 9개 geometry 모두: noise 없는 시뮬레이션 trace에서 field 오차
    약 1e-8까지 복원.
  - 데모 데이터: GDD 301 fs^2(참값 300), TOD 5900 fs^3(참값 6000),
    FWHM 37.4 fs(참값 37.0). 파일로 불러온 PG trace에서 zero delay
    fit 결과 -0.05 fs(참값 0).
  - 창은 위의 작업 순서, 마우스 선택(드래그, 두 번 클릭, Esc), Stop,
    내보내기, 그림 저장으로 확인했습니다.


8. 문제가 생겼을 때, 삭제, 다른 운영체제, 폴더
----------------------------------------------
  - 오류 메시지는 대화창에 나오고, 검은 창(Windows)이나 터미널
    (macOS)에 자세한 내용이 나옵니다. 그 내용을 복사해서 보내 주세요.
  - 삭제: 이 폴더를 지우면 됩니다. 다른 곳에는 아무것도 설치되지
    않습니다.
  - Linux: Python 3.10 이상을 설치하고 2절의 명령을 쓰세요.
  - 폴더: frog(계산 부분: retrieval 알고리즘, 전처리, 시뮬레이션,
    자체 시험), froggui(창과 작업 흐름).


License: MIT (LICENSE 파일).  저자: 김우재, ULS Lab, 연세대학교 화학과.
코드는 Claude Code로 작성했습니다.
