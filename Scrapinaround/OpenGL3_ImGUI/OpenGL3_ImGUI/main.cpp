
#include "App_Class.hpp"
#pragma warning(disable : 4996)
#include <stdio.h>
#include <cstdlib>
#include <conio.h>
#define NOMINMAX
#include <windows.h>
#include <timeapi.h>            // timeBeginPeriod/timeEndPeriod (idozito-granularitas)
#pragma comment(lib, "winmm.lib")
#include <iostream>
#include <sstream>
#include <thread>
#include <array>

#include <implot.h>
#include <imgui.h>
#include <vector>
#include <cmath>    // for sin()
#include <ctime>    // for time()
#include <future>

#include <mutex>
#include <atomic>
#include <memory>
#include <chrono>
#include <fstream>
#include <string>
#include <unordered_map>
#include <algorithm>
#include <limits>
#include <cctype>

#include "kiss_fft.h"
#include "Iir.h"

#define DATA_FILE				"data.bin"		// The name of the file which is storing acquired data.
#define ACQUISITION_DURATION_S	10.0f			// The acquisition duration in seconds.
#define FRAME_LENGTH			1				// The number of samples acquired per get data call.
// A Unicorn belso tesztjele. TRUE eseten az eszkoz nem az elektrodakat meri,
// hanem egy szabalyos, minden csatornan azonos negyszogjelet kuld (~3000 uV) -
// ez az SDK-pelda alapertelmezese volt. Valodi mereshez FALSE kell.
#define TESTSIGNAL_ENABLED		FALSE			// TRUE = tesztjel, FALSE = valodi meres
#define _USE_MATH_DEFINE
#define ALPHA_AVG_BUFFER 512


float FS = 250.0f;                               // futasidoben allitodik a forras szerint (Unicorn/MindRove/CSV)
float DT = 1.0f / FS;

const int fft_sample_size = 2500;                // fix marad (buffer- es tomb-meretek ehhez igazodnak)
float WINDOW_SEC = fft_sample_size * DT;         // FS-fuggo: 250 Hz -> 10 sec, 500 Hz -> 5 sec

// Egyetlen helyen szarmaztat mindent a mintaveteli frekvenciabol.
// A processzalas megkezdese ELOTT kell hivni (adataramlas elott), a GUI szal
// ezeket csak olvassa. A fft_sample_size szandekosan fix (Minimalis strategia).
static void SetSamplingRate(float fs)
{
	FS = fs;
	DT = 1.0f / fs;
	WINDOW_SEC = fft_sample_size * DT;
}

const int f_alpha_low = 8;
const int f_alpha_high = 12;
const int f_alpha_center = 10;
const int filter_with = 4;                       // alfa savszelesseg: 10 +/- 2 Hz = 8-12 Hz (korabban 2 volt, azaz 9-11 Hz)
const double f_theta_center = 5.5;
const double f_theta_width = 3.0;
const double f_beta_center = 21.5;
const double f_beta_width = 17.0;

// Delta es gamma. Ezt a kettot also/felso elkent irjuk le, a center/width paros
// a szuro beallitasakor keszul belole - a gamma felso elet ugyanis a Nyquist
// ala kell huzni, ahogy az EMG savnal is.
//
// A delta also ele 0.5 Hz, de az eloszures 1 Hz-es felulateresztoje ez ala mar
// erosen csillapit: bekapcsolt eloszuressel a sav gyakorlatilag 1-4 Hz. Ha
// valakit a 0.5-1 Hz-es resz is erdekel, a Preprocess fulon kell kikapcsolnia a
// felulateresztot.
const double f_delta_low = 0.5;
const double f_delta_high = 4.0;

// A gamma felso ele szandekosan 45 Hz: feljebb mar a halozati 50 Hz-es notch
// vagja a savot, es a tenyleges jel helyett a notch atmeneti szakaszat
// neznenk.
const double f_gamma_low = 30.0;
const double f_gamma_high = 45.0;
const int chanel_count = 8;
const double PI = 3.14159265358979323846;

// EMG (armband) feldolgozas parameterei. Az Iir lib kozep/szelesseg parosban
// dolgozik, ezert a 20-240 Hz-es savbol center = 130, width = 220 lesz. A felso
// elt futasidoben a Nyquist ala huzzuk, mert alacsonyabb mintavetelnel (pl. egy
// 250 Hz-es felvetel visszajatszasakor) a 240 Hz mar ervenytelen lenne.
// Eloszures (minden forrasra kozos). A rogzites ettol fuggetlen: a RecordSample
// tovabbra is a NYERS mintat irja ki, igy barmelyik felvetel utolag mas
// szuressel is ujra feldolgozhato.
const double f_pre_highpass = 1.0;        // EEG: lassu alapvonal-vandorlas ellen
const double f_pre_highpass_emg = 20.0;   // EMG modban az izomjel savja lentebb nem er
const double f_pre_notch_width = 2.0;     // halozati notch savszelessege
const int PRE_MAX_NOTCH = 2;              // 50 es 100 Hz, ha a Nyquist engedi

const double f_emg_low = 20.0;
const double f_emg_high = 240.0;
const double f_emg_notch_width = 4.0;     // halozati notch savszelessege
const float EMG_RMS_SEC = 0.1f;           // ~100 ms-os RMS ablak
const int EMG_MAX_NOTCH = 4;              // 50, 100, 150, 200 Hz

// A munkamenet elejen a szurok beallasi tranziense es a nyers jel indulasi
// ugrasa nagysagrendekkel nagyobb, mint a jel. Ennyi masodpercet hagyunk ki a
// fuggoleges skalazasbol (elo nezet), illetve a nyito nezetbol (review).
static constexpr float SETTLING_SEC = 2.0f;


// Include unicorn header-file.
#include "unicorn.h"
#include "board_shim.h"

// Include unicorn lib.
#pragma comment(lib, "Unicorn.lib")

void HandleError(int errorCode);
void PrintErrorMessage(int errorCode);

enum class Source { UNICORN, MINDROVE, CSV, TEST };

// A ket MindRove eszkoz ugyanazzal a board ID-val jelentkezik be: a
// MINDROVE_WIFI_BOARD = 0 a gyarto doksijaban is "MindRove Wifi/ARB-ARC" neven
// szerepel. Az SDK-bol tehat nem lehet megkulonboztetni oket, ezert a
// felhasznalo valasztja ki az Initialization ablakban.
enum class MindRoveDevice { ARC, ARMBAND };

// A feldolgozas profilja. Az arc es minden tobbi forras alfa/theta/beta
// elemzest kap, az armband EMG-t (savszures + halozati notch + RMS burkolo).
enum class SignalMode { EEG, EMG };

static SignalMode SignalModeFor(Source source, MindRoveDevice mindrove_device)
{
	if (source == Source::MINDROVE && mindrove_device == MindRoveDevice::ARMBAND)
		return SignalMode::EMG;

	return SignalMode::EEG;
}

static const char* MindRoveDeviceName(MindRoveDevice device)
{
	return (device == MindRoveDevice::ARMBAND) ? "armband" : "arc";
}

// ---------------------------------------------------------------------------
// TODO(arc): ellenorizd az elrendezest - jobb kez okolbe szoritasa a C3-on
// csokkenti a mu-t.
//
// Az arc elektroda-kiosztasa sem az SDK-bol, sem a gyarto publikus doksijabol
// nem derul ki: a board ID kozos az armbanddel ("MindRove Wifi/ARB-ARC"), a
// termekleiras pedig csak annyit mond, hogy "6+2 channel EEG headset" - a
// pozicionevek (C3/Cz/C4 stb.) es a sorrend nincs megadva. Az alabbi listak
// ezert FELTETELEZESEK. Ha a kezi teszt mast mutat, itt kell atirni oket.
// ---------------------------------------------------------------------------
const int ARC_ACTIVE_CHANNELS = 6;                              // "6+2 channel" headset
const int ARC_MU_CHANNELS[] = { 0, 2, 4 };                      // C3 / Cz / C4 feltetelezve
const int ARC_RATIO_CHANNELS[] = { 0, 2, 4 };

// A mu-ritmus savja (8-13 Hz) szelesebb, mint a klasszikus alfa-szuroe.
const double f_mu_center = 10.5;
const double f_mu_width = 5.0;
const double f_mu_low = 8.0;
const double f_mu_high = 13.0;

// A csatornak szerepe eszkozonkent. A munkamenet indulasakor dol el, utana nem
// valtozik; a GUI szal csak olvassa.
struct ChannelProfile
{
	int active_count = 8;
	std::array<std::string, 8> names;
	std::vector<int> alpha_channels;      // alfa/mu RMS es csucsdetektalas forrasa
	std::vector<int> ratio_channels;      // theta/beta arany forrasa
	std::string alpha_label = "Occipital Alpha";
	std::string alpha_plot_title = "Occipital Alpha RMS (CH6-CH8)";
	std::string ratio_plot_title = "Theta/Beta Power Ratio (CH1, CH3, CH5)";
	bool is_central_mu = false;

	double alpha_center = (double)f_alpha_center;
	double alpha_width = (double)filter_with;
	double alpha_search_low = (double)f_alpha_low;
	double alpha_search_high = (double)f_alpha_high;

	std::string JoinNames(const std::vector<int>& channels) const
	{
		std::string text;
		for (size_t i = 0; i < channels.size(); ++i)
		{
			if (i > 0)
				text += ", ";

			if (channels[i] >= 0 && channels[i] < 8)
				text += names[channels[i]];
		}
		return text;
	}
};

// Csak kezdoertekek: a forrast es a CSV utvonalat futasidoben az Initialization
// ablakban lehet valasztani (lasd AcquisitionSettings).
const Source DEFAULT_SOURCE = Source::CSV;
const char* DEFAULT_CSV_FILE_PATH = R"(..\Teszt\Peterson\Petedefocus.csv)";
const char* RECORD_DIR = R"(..\Felvetelek)";   // ide kerulnek a Record gombbal rogzitett felvetelek (a Teszt melle)

const int MINDROVE_BOARD_ID = (int)BoardIds::MINDROVE_WIFI_BOARD;
const char* MINDROVE_IP_ADDRESS = "";
const int MINDROVE_IP_PORT = -1;

struct SharedData {
	std::array<std::vector<float>, 8> data;
	std::mutex mtx;
};

struct SharedVector {
	std::vector<double> points;
	std::mutex mtx;
};

struct SharedInt {
	int integer;
	std::mutex mtx;
};

SharedData g_data_raw;
SharedData g_data;
SharedData g_data_delta;
SharedData g_data_theta;
SharedData g_data_beta;
SharedData g_data_gamma;
SharedData g_data_pre;            // eloszurt jel (HP + notch + CAR)
SharedData g_data_emg_filtered;   // armband: savszurt + notch-olt jel
SharedData g_data_emg_rms;        // armband: RMS burkolo

// Eloszures kapcsoloi. A GUI szal irja, az akvizicios szal mintankent olvassa.
// A szurok MINDIG futnak, a kapcsolo csak azt donti el, hogy a kimenetuk vagy a
// bemenetuk megy tovabb - igy be/kikapcsolaskor nincs uj beallasi tranziens,
// mert a szuro allapota vegig friss marad.
std::atomic<bool> g_pre_highpass{ true };
std::atomic<bool> g_pre_notch{ true };
std::atomic<bool> g_pre_car{ false };

// Az alapertelmezett (Unicorn/CSV/Test) profil: a mostani viselkedes.
static ChannelProfile MakeDefaultProfile()
{
	ChannelProfile profile;
	profile.active_count = 8;
	for (int ch = 0; ch < 8; ++ch)
		profile.names[ch] = "Ch" + std::to_string(ch + 1);

	profile.alpha_channels = { 5, 6, 7 };
	profile.ratio_channels = { 0, 2, 4 };
	profile.alpha_label = "Occipital Alpha";
	profile.alpha_plot_title = "Occipital Alpha RMS (CH6-CH8)";
	profile.ratio_plot_title = "Theta/Beta Power Ratio (CH1, CH3, CH5)";
	profile.is_central_mu = false;
	return profile;
}

// arc: nincs occipitalis elektroda, ezert a kozponti mu-ritmust nezzuk.
static ChannelProfile MakeArcProfile()
{
	ChannelProfile profile;
	profile.active_count = ARC_ACTIVE_CHANNELS;
	for (int ch = 0; ch < 8; ++ch)
		profile.names[ch] = "Ch" + std::to_string(ch + 1);

	profile.alpha_channels.assign(std::begin(ARC_MU_CHANNELS), std::end(ARC_MU_CHANNELS));
	profile.ratio_channels.assign(std::begin(ARC_RATIO_CHANNELS), std::end(ARC_RATIO_CHANNELS));
	profile.alpha_label = "Central mu RMS";
	profile.alpha_plot_title = "Central mu RMS (" + profile.JoinNames(profile.alpha_channels) + ")";
	profile.ratio_plot_title = "Theta/Beta Power Ratio (" + profile.JoinNames(profile.ratio_channels) + ")";
	profile.is_central_mu = true;

	profile.alpha_center = f_mu_center;
	profile.alpha_width = f_mu_width;
	profile.alpha_search_low = f_mu_low;
	profile.alpha_search_high = f_mu_high;
	return profile;
}

// armband: az EEG-elemzes amugy is ki van kapcsolva, mind a 8 csatorna EMG.
static ChannelProfile MakeArmbandProfile()
{
	ChannelProfile profile = MakeDefaultProfile();
	profile.active_count = 8;
	return profile;
}

static ChannelProfile MakeChannelProfile(Source source, MindRoveDevice device)
{
	if (source != Source::MINDROVE)
		return MakeDefaultProfile();

	return (device == MindRoveDevice::ARMBAND) ? MakeArmbandProfile() : MakeArcProfile();
}

// A profil shared_ptr mogott el: a munkamenet indulasakor cserelodik, a GUI szal
// a zar alatt csak a mutatot veszi el, az objektumot mar szabadon olvassa.
std::mutex g_profile_mtx;
std::shared_ptr<const ChannelProfile> g_profile = std::make_shared<const ChannelProfile>(MakeDefaultProfile());

static std::shared_ptr<const ChannelProfile> CurrentProfile()
{
	std::lock_guard<std::mutex> lock(g_profile_mtx);
	return g_profile;
}

static void SetCurrentProfile(const ChannelProfile& profile)
{
	std::lock_guard<std::mutex> lock(g_profile_mtx);
	g_profile = std::make_shared<const ChannelProfile>(profile);
}
SharedInt g_int;
SharedInt g_disp_iteration;
SharedVector g_points;
SharedVector g_theta_beta_ratio;
SharedVector g_alpha_rms;         // occipitalis alfa / kozponti mu RMS

// ---------------------------------------------------------------------------
// Akvizicios munkamenet.
//
// Ket kulon flag, mert ket kulon eletciklus:
//   g_app_running  - az egesz program el; a GUI ablak bezarasakor valt hamisra.
//   g_acq_running  - fut-e eppen akvizicio. A GUI szal inditja/allitja, az
//                    akvizicios ciklusok ezt figyelik. Akkor is hamisra valt,
//                    ha a forras magatol ert veget (pl. a CSV vegigert), igy a
//                    GUI-bol latszik, hogy a munkamenet lezarult. Korabban egy
//                    kozos g_running volt, ezert a CSV vegen az egesz program
//                    "leallt" es nem lehetett ujra inditani semmit.
// ---------------------------------------------------------------------------
std::atomic<bool> g_app_running{ true };
std::atomic<bool> g_acq_running{ false };

// Szunet: a munkamenet el, csak nem fogyaszt/termel mintat. A Stop-tol az
// kulonbozteti meg, hogy innen folytathato (Continue), mig a Stop lezarja a
// szalat es utana csak uj munkamenet indithato.
// Csak rogzitett/szintetikus forrasnal ertelmes - lasd SourceSupportsPause().
std::atomic<bool> g_acq_paused{ false };

// Az aktualis munkamenet parameterei. Inditaskor a GUI szal irja, az akvizicios
// szal indulaskor egyszer olvassa; a hibauzenetet visszafele adja at.
struct AcquisitionSettings
{
	std::mutex mtx;
	Source source = DEFAULT_SOURCE;
	std::string csv_path = DEFAULT_CSV_FILE_PATH;
	std::string unicorn_serial;          // az Initialization ablakban valasztott eszkoz
	MindRoveDevice mindrove_device = MindRoveDevice::ARC;
	std::string last_error;
};

AcquisitionSettings g_settings;

// A munkamenet feldolgozasi modja. Az akvizicios ag allitja be az adataramlas
// ELOTT, ugyanugy, mint a SetSamplingRate-et; a GUI szal csak olvassa, ebbol
// dolni el, hogy EEG- vagy EMG-fuleket mutat.
std::atomic<SignalMode> g_signal_mode{ SignalMode::EEG };

void Data_aquisition();   // az akvizicios szal belepesi pontja

static std::thread g_acq_thread;

// Leallitja a fuato munkamenetet es megvarja a szal veget. Akkor is helyes, ha
// az akvizicio mar magatol befejezodott: ilyenkor csak a szalat aratja le.
static void StopAcquisition()
{
	g_acq_running.store(false);
	g_acq_paused.store(false);   // kulonben egy szuneteltetett szal a varakozasban ragadna
	if (g_acq_thread.joinable())
		g_acq_thread.join();
}

static void StartAcquisition(Source source, const std::string& csv_path, const std::string& unicorn_serial,
	MindRoveDevice mindrove_device)
{
	StopAcquisition();   // egy korabbi (esetleg mar befejezodott) munkamenet lezarasa

	{
		std::lock_guard<std::mutex> lock(g_settings.mtx);
		g_settings.mindrove_device = mindrove_device;
		g_settings.source = source;
		g_settings.csv_path = csv_path;
		g_settings.unicorn_serial = unicorn_serial;
		g_settings.last_error.clear();
	}

	g_acq_paused.store(false);
	g_acq_running.store(true);
	g_acq_thread = std::thread(Data_aquisition);
}

static Source CurrentSource()
{
	std::lock_guard<std::mutex> lock(g_settings.mtx);
	return g_settings.source;
}

static std::string CurrentCsvPath()
{
	std::lock_guard<std::mutex> lock(g_settings.mtx);
	return g_settings.csv_path;
}

static std::string CurrentUnicornSerial()
{
	std::lock_guard<std::mutex> lock(g_settings.mtx);
	return g_settings.unicorn_serial;
}

static MindRoveDevice CurrentMindRoveDevice()
{
	std::lock_guard<std::mutex> lock(g_settings.mtx);
	return g_settings.mindrove_device;
}

// A felvetel fejlecebe kerulo eszkoznev. Ebbol tudja a visszajatszas, hogy
// EEG- vagy EMG-modban kell megnyitni a fajlt.
static const char* CurrentDeviceTag()
{
	switch (CurrentSource())
	{
	case Source::MINDROVE: return MindRoveDeviceName(CurrentMindRoveDevice());
	case Source::UNICORN:  return "unicorn";
	case Source::TEST:     return "test";
	case Source::CSV:
	default:               return "csv";
	}
}

// Parositott Unicorn eszkozok listaja. A GUI szalrol hivjuk, a Scan gombra;
// nem folyamatosan, mert a lekerdezes eltarthat egy pillanatig.
static std::vector<std::string> EnumerateUnicornDevices(std::string& error)
{
	std::vector<std::string> serials;
	error.clear();

	uint32_t count = 0;
	int code = UNICORN_GetAvailableDevices(NULL, &count, TRUE);
	if (code != UNICORN_ERROR_SUCCESS)
	{
		error = "UNICORN_GetAvailableDevices failed (code " + std::to_string(code) + ")";
		return serials;
	}

	if (count == 0)
	{
		error = "No paired Unicorn device found.";
		return serials;
	}

	std::unique_ptr<UNICORN_DEVICE_SERIAL[]> devices(new UNICORN_DEVICE_SERIAL[count]);
	code = UNICORN_GetAvailableDevices(devices.get(), &count, TRUE);
	if (code != UNICORN_ERROR_SUCCESS)
	{
		error = "UNICORN_GetAvailableDevices failed (code " + std::to_string(code) + ")";
		return serials;
	}

	for (uint32_t i = 0; i < count; ++i)
	{
		// A sorozatszam nem feltetlenul nullaval lezart, ha kitolti a mezot.
		const char* text = devices[i];
		size_t length = 0;
		while (length < UNICORN_SERIAL_LENGTH_MAX && text[length] != '\0')
			length++;

		serials.push_back(std::string(text, length));
	}

	return serials;
}

static std::string CurrentError()
{
	std::lock_guard<std::mutex> lock(g_settings.mtx);
	return g_settings.last_error;
}

// Az akvizicios szalrol hivando, ha a munkamenet hibaval all le.
static void SetAcquisitionError(const std::string& message)
{
	std::cerr << message << "\n";
	std::lock_guard<std::mutex> lock(g_settings.mtx);
	g_settings.last_error = message;
}

// ---------------------------------------------------------------------------
// Felvetel-visszanezes (review).
//
// Kulon ut az akviziciotol: a fajlt egeszben betoltjuk, egyszer vegigszurjuk,
// es utana mar csak rajzoljuk. Nincs korpuffer es nincs idozites, ezert a
// teljes felvetel egyszerre lathato, szabadon gorgetheto es nagyithato -
// szemben az elo nezettel, ahol csak egy ablaknyi mult letezik.
//
// A Recording a betoltes utan valtozatlan, ezert a GUI-nak eleg a shared_ptr-t
// elvennie a zar alatt; magat az adatot mar zar nelkul olvashatja.
// ---------------------------------------------------------------------------
struct Recording
{
	std::string path;
	float sampling_rate = 250.0f;
	std::array<std::vector<float>, 8> raw;      // csatorna-atlag levonva, mint az elo Raw nezetben
	std::array<std::vector<float>, 8> delta;
	std::array<std::vector<float>, 8> alpha;
	std::array<std::vector<float>, 8> theta;
	std::array<std::vector<float>, 8> beta;
	std::array<std::vector<float>, 8> gamma;
	std::vector<float> occipital_rms;
	std::vector<double> ratio;
	std::vector<double> alpha_peak_times;   // masodpercben
	size_t skipped_rows = 0;

	// EMG (armband) felvetel. A mod a fajl "# device=" fejlecebol derul ki; EEG
	// felvetelnel ezek a tombok uresek maradnak es az EEG fulek jelennek meg.
	SignalMode mode = SignalMode::EEG;
	std::string device;
	std::array<std::vector<float>, 8> emg_filtered;
	std::array<std::vector<float>, 8> emg_rms;

	// Eloszurt jel es a betolteskori kapcsoloallas. A kapcsolok atallitasa utan
	// ujra kell tolteni a felvetelt, ezert a fejlecben kiirjuk, mivel keszult.
	std::array<std::vector<float>, 8> filtered;
	bool pre_highpass = true;
	bool pre_notch = true;
	bool pre_car = false;

	// A felvetel sajat csatornaprofilja (a "# device=" es "# channels=" fejlecbol).
	ChannelProfile profile;

	size_t SampleCount() const { return raw[0].size(); }
	double DurationSec() const { return sampling_rate > 0.0f ? (double)raw[0].size() / (double)sampling_rate : 0.0; }

	// A nyito nezet a beallasi szakasz utan kezdodik: az elso masodpercekben a
	// szurok tranziense es a nyers jel indulasi ugrasa nagysagrendekkel nagyobb,
	// mint a jel, es teljesen elnyomna a fuggoleges skalat. Balra gorgetve a
	// tranziens tovabbra is megnezheto.
	double ViewStartSec() const
	{
		return (DurationSec() > (double)SETTLING_SEC * 2.0) ? (double)SETTLING_SEC : 0.0;
	}
};

std::mutex g_review_mtx;
std::shared_ptr<const Recording> g_review;
std::string g_review_error;
std::atomic<bool> g_review_loading{ false };

static std::shared_ptr<const Recording> CurrentReview()
{
	std::lock_guard<std::mutex> lock(g_review_mtx);
	return g_review;
}

static std::string CurrentReviewError()
{
	std::lock_guard<std::mutex> lock(g_review_mtx);
	return g_review_error;
}

static void StartReview(const std::string& path);   // implementacio a szurok utan
static void StopReview();

// ---------------------------------------------------------------------------
// Nyers adat rogzitese CSV-be.
// Inditas/leallitas a GUI szalrol (Start/Stop recording), iras az akvizicios
// szalrol mintankent. A formatum megegyezik a Teszt/ alatti felvetelekkel,
// igy a rogzitett fajl a Source::CSV agon visszajatszhato.
// ---------------------------------------------------------------------------
// ---------------------------------------------------------------------------
// Fajlnyitas ekezetes utvonallal.
//
// Az ImGui szovegmezoje UTF-8-at ad vissza, a narrow std::ifstream/ofstream
// viszont a rendszer ANSI kodlapjaban (magyar Windowson CP1250) ertelmezi a
// nevet. Egy "..\Teszt\Balint\Focus.csv" utvonal igy soha nem nyilik meg: az
// "a" ket UTF-8 bajtja (C3 A1) nem az az egy CP1250 bajt (E1), amit a
// fajlrendszer var - a program "Error opening CSV file"-t ir ki, holott a fajl
// ott van. Ezert minden fajlnyitas elott UTF-16-ra alakitunk, es az MSVC szeles
// karakteres overloadjat hasznaljuk. Ha a szoveg nem ervenyes UTF-8 (pl. valaki
// ANSI kodlapu utvonalat illeszt be), marad a regi, narrow ut.
// ---------------------------------------------------------------------------
static bool TryUtf8ToWide(const std::string& text, std::wstring& out)
{
	out.clear();
	if (text.empty())
		return true;

	const int needed = MultiByteToWideChar(CP_UTF8, MB_ERR_INVALID_CHARS,
		text.data(), (int)text.size(), nullptr, 0);
	if (needed <= 0)
		return false;

	out.resize((size_t)needed);
	return MultiByteToWideChar(CP_UTF8, MB_ERR_INVALID_CHARS,
		text.data(), (int)text.size(), &out[0], needed) == needed;
}

static void OpenInputFile(std::ifstream& file, const std::string& path)
{
	std::wstring wide;
	if (TryUtf8ToWide(path, wide))
		file.open(wide.c_str(), std::ios::in);
	else
		file.open(path.c_str(), std::ios::in);
}

static void OpenOutputFile(std::ofstream& file, const std::string& path)
{
	std::wstring wide;
	if (TryUtf8ToWide(path, wide))
		file.open(wide.c_str(), std::ios::out | std::ios::trunc);
	else
		file.open(path.c_str(), std::ios::out | std::ios::trunc);
}

static void CreateDirectoryUtf8(const std::string& path)
{
	std::wstring wide;
	if (TryUtf8ToWide(path, wide))
		CreateDirectoryW(wide.c_str(), nullptr);
	else
		CreateDirectoryA(path.c_str(), nullptr);
}

struct Recorder
{
	std::mutex mtx;
	std::ofstream file;
	std::atomic<bool> active{ false };   // gyors kiszallas a mintankenti uton
	std::string path;
	unsigned long long sample_count = 0;
	float sampling_rate = 0.0f;          // 0 = meg nem tudjuk (nem jott minta)
	bool header_written = false;         // a fejlec az elso mintanal keszul
};

struct RecordingStatus
{
	bool active = false;
	std::string path;
	unsigned long long sample_count = 0;
	float sampling_rate = 0.0f;
};

Recorder g_recorder;

static std::string MakeRecordingPath()
{
	const std::time_t now = std::time(nullptr);
	const std::tm* local_time = std::localtime(&now);
	char stamp[32] = {};
	if (local_time != nullptr)
		std::strftime(stamp, sizeof(stamp), "%Y%m%d_%H%M%S", local_time);

	return std::string(RECORD_DIR) + R"(\rec_)" + stamp + ".csv";
}

// A GUI szalrol hivando.
static bool StartRecording()
{
	std::lock_guard<std::mutex> lock(g_recorder.mtx);
	if (g_recorder.file.is_open())
		return true;

	CreateDirectoryUtf8(RECORD_DIR);   // ha mar letezik, a hibat szandekosan elnyeljuk

	const std::string path = MakeRecordingPath();
	OpenOutputFile(g_recorder.file, path);
	if (!g_recorder.file.is_open())
	{
		std::cerr << "Error creating recording file: " << path << "\n";
		return false;
	}

	g_recorder.path = path;
	g_recorder.sample_count = 0;
	g_recorder.sampling_rate = 0.0f;    // meg nem tudjuk; az elso mintanal derul ki
	g_recorder.header_written = false;

	// A fejlecet szandekosan NEM itt irjuk ki. Az FS-t az akvizicios ag allitja be
	// a munkamenet indulasakor, a Unicorn ag viszont csak azutan, hogy a konzolon
	// kivalasztottad az eszkozt - addig a Record gomb mar aktiv. Ha itt irnank a
	// fejlecet, az elozo munkamenet rataja kerulne bele. Az elso rogzitett minta
	// pillanataban viszont mar biztosan a valodi eszkozrata van ervenyben.

	g_recorder.active.store(true);
	std::cout << "Recording started: " << path << std::endl;
	return true;
}

// A GUI szalrol es a program leallitasakor hivando.
static void StopRecording()
{
	std::lock_guard<std::mutex> lock(g_recorder.mtx);
	if (!g_recorder.file.is_open())
		return;

	g_recorder.active.store(false);
	g_recorder.file.flush();
	g_recorder.file.close();

	// Ha egy minta sem jott (pl. az akvizicio el sem indult), a fajl ures: sem
	// fejlec, sem adat nincs benne. Nem hagyunk maga utan nulla bajtos fajlt.
	if (!g_recorder.header_written)
	{
		std::remove(g_recorder.path.c_str());
		std::cout << "Recording discarded (no samples): " << g_recorder.path << std::endl;
		g_recorder.path.clear();
		return;
	}

	std::cout << "Recording stopped: " << g_recorder.path
		<< " (" << g_recorder.sample_count << " samples @ "
		<< g_recorder.sampling_rate << " Hz)" << std::endl;
}

// Az akvizicios szalrol hivando, mintankent.
static void RecordSample(const std::array<float, 8>& sample)
{
	if (!g_recorder.active.load(std::memory_order_relaxed))
		return;

	std::lock_guard<std::mutex> lock(g_recorder.mtx);
	if (!g_recorder.file.is_open())   // a GUI kozben leallithatta
		return;

	// A fejlec az elso mintanal keszul el: ekkor mar fut az akvizicio, tehat az FS
	// a valodi eszkozrata (Unicorn 250, MindRove tipikusan 500). Mindket sort
	// kihagyja a TryParseCsvRow visszajatszaskor, mert nem parse-olhato szam.
	if (!g_recorder.header_written)
	{
		const char* device = CurrentDeviceTag();

		// A CSV 8 oszlopos marad a visszafele kompatibilitas miatt; a nem hasznalt
		// oszlopokba 0 kerul, a valodi csatornaszamot a "# channels=" adja meg.
		const int channels = CurrentProfile()->active_count;

		g_recorder.sampling_rate = FS;
		g_recorder.file << "# fs=" << FS << "\n";
		g_recorder.file << "# device=" << device << "\n";
		g_recorder.file << "# channels=" << channels << "\n";
		g_recorder.file << "EEG 1, EEG 2, EEG 3, EEG 4, EEG 5, EEG 6, EEG 7, EEG 8\n";
		g_recorder.header_written = true;
		std::cout << "Recording rate: " << FS << " Hz, device: " << device
			<< ", channels: " << channels << std::endl;
	}

	char line[512];
	const int length = snprintf(line, sizeof(line),
		"%.3f, %.3f, %.3f, %.3f, %.3f, %.3f, %.3f, %.3f\n",
		sample[0], sample[1], sample[2], sample[3],
		sample[4], sample[5], sample[6], sample[7]);

	if (length > 0 && length < (int)sizeof(line))
		g_recorder.file.write(line, length);

	g_recorder.sample_count++;
	if ((g_recorder.sample_count % 250) == 0)   // kb. masodpercenkent, osszeomlas ellen
		g_recorder.file.flush();
}

static RecordingStatus GetRecordingStatus()
{
	RecordingStatus status;
	std::lock_guard<std::mutex> lock(g_recorder.mtx);
	status.active = g_recorder.file.is_open();
	status.path = g_recorder.path;
	status.sample_count = g_recorder.sample_count;
	status.sampling_rate = g_recorder.sampling_rate;
	return status;
}

// Csak a fajlnev; a teljes utvonal nem ferne el a fo ablak felso soraban.
static std::string RecordingFileName(const std::string& path)
{
	return path.substr(path.find_last_of("\\/") + 1);
}

// Elo eszkoznel nincs szunet: az eszkoz folyamatosan kuld, a megallitott
// feldolgozas csak eldobott mintakat vagy felgyulo eszkozpuffert jelentene.
// Csak a rogzitett (CSV) es a szintetikus (TEST) forras szuneteltetheto.
static bool SourceSupportsPause(Source source)
{
	return source == Source::CSV || source == Source::TEST;
}

static constexpr float PLOT_HEIGHT = 200.0f;
static constexpr ImVec4 SIGNAL_LINE_COLOR = ImVec4(0.0f, 1.0f, 1.0f, 1.0f);
static constexpr float SIGNAL_LINE_WEIGHT = 2.5f;
static constexpr ImPlotFlags PLOT_FLAGS = ImPlotFlags_NoInputs | ImPlotFlags_NoMenus;
static constexpr ImPlotAxisFlags PLOT_AXIS_FLAGS = ImPlotAxisFlags_AutoFit;

static bool HasDisplayWindowChanged(const char* window_title, int display_iteration)
{
	static std::unordered_map<std::string, int> last_iterations;
	int& last_iteration = last_iterations[window_title];
	const bool changed = last_iteration != display_iteration;
	last_iteration = display_iteration;
	return changed;
}

static void SetupNextPlotView(bool display_window_changed)
{
	if (display_window_changed)
	{
		ImPlot::SetNextAxesToFit();
	}
}

// ---------------------------------------------------------------------------
// Beallasi szakasz es tengelyrogzites.
//
// Egy munkamenet elejen a puffer elejere a szurok beallasi tranziense es a nyers
// jel indulasi ugrasa kerul (a teszt-CSV elso soraiban pl. 100 000 uV korul).
// A tranziens az elso ablak vegeig bent marad a korpufferben, ezert az ELSO
// ablakban a beallasi szakaszt kihagyjuk a tengelyszamitasbol. A masodik
// ablaktol a tranziens mar felul lett irva, ott a teljes puffer ervenyes.
// ---------------------------------------------------------------------------
static int SettlingSampleCount()
{
	return std::min((int)(FS * SETTLING_SEC), fft_sample_size / 2);
}

// A fuggoleges tengely beallitasa. Ketfele kell belole:
//
//  - Robust: a nyers es szurt csatornajelekre. Ott egy elektroda-pattanas vagy
//    mozgasi mutermek nem resze a vizsgalt jelnek: ha a tengely rea all, a
//    valodi jel egy teljes ablakon at lapos vonalla zsugorodik. Ezert nem a
//    szelsoertekekre skalazunk, hanem percentilisekre - a jel tulnyomo resze
//    hatarozza meg a tartomanyt, a ritka kiugrasok kilognak a kepbol.
//  - Full: a szarmaztatott gorbekre (alfa/mu RMS, theta/beta arany). Ott a
//    kiugro ertek nem zaj, hanem maga az eredmeny - egy hirtelen megugro arany
//    epp az, amit nezni akarunk -, ezert nem szabad levagni.
enum class AxisScaling { Robust, Full };

// Szelsoertekek kis rahagyassal; a NaN-okat (varrat-kihagyas) atlepi.
template <typename T>
static bool ComputeFullRange(const std::vector<T>& data, int begin, int end,
	int stride, double& out_min, double& out_max)
{
	if (stride < 1)
		stride = 1;

	bool any = false;
	double lo = 0.0;
	double hi = 0.0;
	for (int i = begin; i < end; i += stride)
	{
		const double value = (double)data[i];
		if (!std::isfinite(value))
			continue;

		if (!any)
		{
			lo = value;
			hi = value;
			any = true;
			continue;
		}

		lo = std::min(lo, value);
		hi = std::max(hi, value);
	}

	if (!any || !(hi > lo))
		return false;

	const double margin = (hi - lo) * 0.05;
	out_min = lo - margin;
	out_max = hi + margin;
	return true;
}

static constexpr double ROBUST_LOW_PERCENTILE = 0.02;
static constexpr double ROBUST_HIGH_PERCENTILE = 0.98;
static constexpr double ROBUST_RANGE_SCALE = 2.0;    // a 2-98%-os sav ketszerese

template <typename T>
static bool ComputeRobustRange(const std::vector<T>& data, int begin, int end,
	int stride, double& out_min, double& out_max)
{
	if (stride < 1)
		stride = 1;

	// A varrat-kihagyas NaN-okat tesz a tombbe; azokat ki kell szurni.
	std::vector<double> valid;
	valid.reserve(std::max(0, (end - begin) / stride + 1));
	for (int i = begin; i < end; i += stride)
	{
		const double value = (double)data[i];
		if (std::isfinite(value))
			valid.push_back(value);
	}

	if (valid.size() < 8)
		return false;

	const size_t low_index = (size_t)(valid.size() * ROBUST_LOW_PERCENTILE);
	const size_t high_index = std::min(valid.size() - 1, (size_t)(valid.size() * ROBUST_HIGH_PERCENTILE));

	std::nth_element(valid.begin(), valid.begin() + low_index, valid.end());
	const double low = valid[low_index];
	std::nth_element(valid.begin(), valid.begin() + high_index, valid.end());
	const double high = valid[high_index];

	if (!(high > low))
		return false;

	// A savot kitagitjuk, hogy a jel normal csucsai is belefojenek, es csak a
	// nagysagrendekkel nagyobb mutermek logjon ki.
	const double center = (low + high) * 0.5;
	const double half = (high - low) * 0.5 * ROBUST_RANGE_SCALE;

	out_min = center - half;
	out_max = center + half;
	return true;
}

template <typename T>
static bool ComputeAxisRange(AxisScaling scaling, const std::vector<T>& data,
	int begin, int end, int stride, double& out_min, double& out_max)
{
	return (scaling == AxisScaling::Full)
		? ComputeFullRange(data, begin, end, stride, out_min, out_max)
		: ComputeRobustRange(data, begin, end, stride, out_min, out_max);
}

// BeginPlot utan, a rajzolas elott hivando. Igazzal ter vissza, ha rogzitette
// a tengelyt.
template <typename T>
static bool SetupSignalAxes(const char* x_label, const char* y_label,
	const std::vector<T>& data, int display_iteration, int write_index,
	AxisScaling scaling = AxisScaling::Robust)
{
	// Az elso ablakban csak a beallasi szakaszon tuli, mar megirt reszt nezzuk;
	// kesobb a teljes puffer ervenyes adat.
	const int begin = (display_iteration == 0) ? SettlingSampleCount() : 0;
	const int end = (display_iteration == 0)
		? std::min((int)data.size(), write_index)
		: (int)data.size();

	double lo = 0.0;
	double hi = 0.0;
	const bool fixed_y = ComputeAxisRange(scaling, data, begin, end, 1, lo, hi);

	ImPlot::SetupAxes(x_label, y_label, PLOT_AXIS_FLAGS,
		fixed_y ? ImPlotAxisFlags_None : PLOT_AXIS_FLAGS);

	if (fixed_y)
		ImPlot::SetupAxisLimits(ImAxis_Y1, lo, hi, ImPlotCond_Always);

	return fixed_y;
}

// Piros fuggoleges vonal: a korpufferben eppen ott tart a kiiras.
// BeginPlot/EndPlot kozott hivando.
static void PlotWriteCursor(int write_index, int display_iteration)
{
	double xs[] = { ((double)write_index / FS) + (double)display_iteration * WINDOW_SEC };
	ImPlot::SetNextLineStyle(ImVec4(1, 0, 0, 1), 4.0f);
	ImPlot::PlotInfLines("current space", xs, 1, ImPlotItemFlags_NoLegend, true);
}

// CH6-CH8 atlagabol csuszoablakos RMS, gorgo osszeggel: O(N) a korabbi
// O(N * ablak) helyett. Az elo nezet ezt kepkockankent szamolta ujra, review
// modban pedig egy hosszu felvetelen a regi valtozat hasznalhatatlan lenne.
// A csatornalista a profilbol jon: Unicornnal az occipitalis CH6-8, arc-nal a
// kozponti mu-csatornak. A szamitas maga valtozatlan.
static float AlphaGroupMean(const std::array<std::vector<float>, 8>& alpha,
	const std::vector<int>& channels, int index)
{
	if (channels.empty())
		return 0.0f;

	double sum = 0.0;
	for (int ch : channels)
	{
		if (ch >= 0 && ch < 8 && index < (int)alpha[ch].size())
			sum += alpha[ch][index];
	}

	return (float)(sum / channels.size());
}

static void ComputeAlphaGroupRms(const std::array<std::vector<float>, 8>& alpha,
	const std::vector<int>& channels, int rms_window, std::vector<float>& out_rms)
{
	const int reference = (!channels.empty() && channels[0] >= 0 && channels[0] < 8) ? channels[0] : 0;
	const int size = (int)alpha[reference].size();
	out_rms.assign(size, 0.0f);
	if (size <= 0 || rms_window <= 0 || channels.empty())
		return;

	double sumsq = 0.0;
	for (int i = 0; i < size; ++i)
	{
		const float mean = AlphaGroupMean(alpha, channels, i);
		sumsq += (double)mean * (double)mean;

		const int begin = std::max(0, i - rms_window + 1);
		if (i - rms_window >= 0)
		{
			const float old_mean = AlphaGroupMean(alpha, channels, i - rms_window);
			sumsq -= (double)old_mean * (double)old_mean;
		}

		const int count = i - begin + 1;
		out_rms[i] = (count > 0) ? (float)std::sqrt(sumsq / count) : 0.0f;
	}
}

static void RemoveChannelMean(std::array<std::vector<float>, 8>& data)
{
	for (int ch = 0; ch < 8; ++ch)
	{
		if (data[ch].empty())
			continue;

		double sum = 0.0;
		for (float sample : data[ch])
			sum += sample;

		const float mean = static_cast<float>(sum / data[ch].size());
		for (float& sample : data[ch])
			sample -= mean;
	}
}

// Lassu alapvonal levonasa csuszoablakos (kozepre igazitott) atlaggal.
//
// A RemoveChannelMean csak egy konstanst von le, igy a masodperces nagysagrendu
// elektroda-drift bentmarad. Szaraz EMG-elektrodanal ez tobb ezer uV is lehet,
// es a fuggoleges auto-skalazas rea all: a tenyleges jel lapos savva zsugorodik.
// Ez gyakorlatilag egy enyhe felulatereszto; az ablakhossz szabja meg, hol van a
// vagasi frekvencia (~0.44/ablakhossz).
static void RemoveSlowBaseline(std::array<std::vector<float>, 8>& data, int window)
{
	if (window < 3)
		return;

	const int half = window / 2;

	for (int ch = 0; ch < 8; ++ch)
	{
		std::vector<float>& channel = data[ch];
		const int n = (int)channel.size();
		if (n < window)
			continue;

		std::vector<float> baseline(n, 0.0f);

		// Gorgo osszeg, hogy az egesz O(N) legyen es ne O(N * ablak).
		double sum = 0.0;
		int count = 0;
		for (int i = 0; i <= std::min(half, n - 1); ++i)
		{
			sum += channel[i];
			count++;
		}

		for (int i = 0; i < n; ++i)
		{
			baseline[i] = (count > 0) ? (float)(sum / count) : 0.0f;

			const int add = i + half + 1;
			const int remove = i - half;
			if (add < n)
			{
				sum += channel[add];
				count++;
			}
			if (remove >= 0)
			{
				sum -= channel[remove];
				count--;
			}
		}

		for (int i = 0; i < n; ++i)
			channel[i] -= baseline[i];
	}
}

// A write-kurzor korul kihagyunk egy szakaszt a rajzolasbol.
//
// Ket oka van. Egyreszt a korpufferben a kurzortol jobbra meg az elozo
// korbefordulas adata all, ami egy teljes ablaknyival (5-10 s) regebbi: a ket
// szakasz osszeer, es a varratnal latszolagos ugras jelenik meg. Masreszt a
// RemoveSlowBaseline ablaka atlog a varraton, es ket tavoli idopontot atlagol
// ossze - az igy kapott hibas alapvonal nagy tuskekent jelenne meg. Ezert a
// kitakaras a varrat KORUL szimmetrikus, es legalabb akkora, mint az alapvonal
// ablakanak a fele. A NaN-okat az ImPlot a SkipNaN hatasara kihagyja.
static void BlankWriteSeam(std::array<std::vector<float>, 8>& data, int write_index, int half_width)
{
	const int half = std::max(2, half_width);

	for (int ch = 0; ch < 8; ++ch)
	{
		const int n = (int)data[ch].size();
		if (n <= 2 * half + 1)
			continue;

		for (int k = -half; k <= half; ++k)
			data[ch][((write_index + k) % n + n) % n] = std::numeric_limits<float>::quiet_NaN();
	}
}

static constexpr int CHANNEL_GRID_ROWS = 4;
static constexpr int CHANNEL_GRID_COLS = 2;
static constexpr ImPlotSubplotFlags CHANNEL_GRID_FLAGS =
	ImPlotSubplotFlags_LinkAllX | ImPlotSubplotFlags_NoMenus;

static const char* SourceName(Source source)
{
	switch (source)
	{
	case Source::UNICORN:  return "Unicorn";
	case Source::MINDROVE: return "MindRove";
	case Source::CSV:      return "CSV";
	case Source::TEST:     return "Test signal";
	default:               return "?";
	}
}

// ---------------------------------------------------------------------------
// Media-gombok. Az ImGui alap fontja (ProggyClean) csak ASCII, a Unicode media
// jelek (U+25B6 stb.) nem lennenek benne, ezert az ikonokat magunk rajzoljuk az
// ImDrawList primitivjeivel. Igy nem fuggunk rendszerfonttol es DPI-n is eles.
// ---------------------------------------------------------------------------
enum class MediaIcon { Play, Pause, Stop, Record, RecordStop };

static constexpr float MEDIA_BUTTON_SIZE = 30.0f;

static bool MediaButton(const char* id, MediaIcon icon, bool enabled, const char* tooltip)
{
	const ImVec2 size(MEDIA_BUTTON_SIZE, MEDIA_BUTTON_SIZE);
	const ImVec2 origin = ImGui::GetCursorScreenPos();

	if (!enabled)
		ImGui::BeginDisabled();

	const bool pressed = ImGui::InvisibleButton(id, size);
	const bool hovered = ImGui::IsItemHovered();
	const bool held = ImGui::IsItemActive();
	// Tiltott gombnal is jarjon a tooltip: ott a legfontosabb megmondani, miert tiltott.
	const bool hovered_for_tip = ImGui::IsItemHovered(ImGuiHoveredFlags_AllowWhenDisabled);

	ImDrawList* draw = ImGui::GetWindowDrawList();
	const ImU32 frame = ImGui::GetColorU32(held ? ImGuiCol_ButtonActive
		: hovered ? ImGuiCol_ButtonHovered : ImGuiCol_Button);
	draw->AddRectFilled(origin, ImVec2(origin.x + size.x, origin.y + size.y), frame, 4.0f);

	const float cx = origin.x + size.x * 0.5f;
	const float cy = origin.y + size.y * 0.5f;
	const float r = size.x * 0.25f;

	const ImU32 mark = enabled ? IM_COL32(236, 236, 236, 255) : IM_COL32(110, 115, 125, 255);
	const ImU32 red = enabled ? IM_COL32(232, 62, 62, 255) : IM_COL32(120, 70, 70, 255);

	switch (icon)
	{
	case MediaIcon::Play:
		draw->AddTriangleFilled(ImVec2(cx - r * 0.65f, cy - r),
			ImVec2(cx + r, cy),
			ImVec2(cx - r * 0.65f, cy + r), mark);
		break;
	case MediaIcon::Pause:
		draw->AddRectFilled(ImVec2(cx - r * 0.8f, cy - r), ImVec2(cx - r * 0.2f, cy + r), mark);
		draw->AddRectFilled(ImVec2(cx + r * 0.2f, cy - r), ImVec2(cx + r * 0.8f, cy + r), mark);
		break;
	case MediaIcon::Stop:
		draw->AddRectFilled(ImVec2(cx - r * 0.85f, cy - r * 0.85f),
			ImVec2(cx + r * 0.85f, cy + r * 0.85f), mark);
		break;
	case MediaIcon::Record:
		draw->AddCircleFilled(ImVec2(cx, cy), r, red, 28);
		break;
	case MediaIcon::RecordStop:
		draw->AddRectFilled(ImVec2(cx - r * 0.85f, cy - r * 0.85f),
			ImVec2(cx + r * 0.85f, cy + r * 0.85f), red);
		break;
	}

	if (!enabled)
		ImGui::EndDisabled();

	if (hovered_for_tip && tooltip != nullptr)
		ImGui::SetTooltip("%s", tooltip);

	return pressed;
}

// Egy sav 8 csatornaja egyseges racsban, kozos idotengellyel.
static void DrawChannelGrid(const char* grid_id, SharedData& source, const char* y_label,
	bool remove_mean, bool with_alpha_peaks)
{
	std::array<std::vector<float>, 8> local_data;
	int local_index = 0;
	int iteration = 0;

	{
		std::lock_guard<std::mutex> data_lock(source.mtx);
		for (int i = 0; i < 8; ++i)
			local_data[i] = source.data[i];
	}
	{
		std::lock_guard<std::mutex> int_lock(g_int.mtx);
		local_index = g_int.integer;
	}
	{
		std::lock_guard<std::mutex> disp_lock(g_disp_iteration.mtx);
		iteration = g_disp_iteration.integer;
	}

	// A varrat korul ennyit takarunk ki. Alapvonal-levonas eseten legalabb az
	// ablak felet, kulonben a szuro varratnal keletkezo hibaja latszana.
	int seam_half = std::max(4, fft_sample_size / 100);

	if (remove_mean)
	{
		// EMG-nel a konstans atlag keves: a szaraz elektroda driftje tobb ezer uV
		// is lehet, es elnyomja a jelet. Ott lassu alapvonalat vonunk le (~0.2 s,
		// azaz kb. 2 Hz-es felulatereszto), ami a 20-240 Hz-es EMG-savbol semmit
		// nem visz el. EEG-ben marad a konstans atlag, hogy a delta/theta savot
		// ne csorbitsuk es az eddigi kep valtozatlan legyen.
		if (g_signal_mode.load() == SignalMode::EMG)
		{
			const int baseline_window = std::max(3, (int)(0.2f * FS));
			RemoveSlowBaseline(local_data, baseline_window);
			seam_half = std::max(seam_half, baseline_window / 2 + 4);
		}
		else
		{
			RemoveChannelMean(local_data);
		}
	}

	BlankWriteSeam(local_data, local_index, seam_half);

	std::vector<int> peak_indices;
	std::vector<float> peak_times;
	if (with_alpha_peaks)
	{
		{
			std::lock_guard<std::mutex> points_lock(g_points.mtx);
			peak_indices.reserve(g_points.points.size());
			for (double p : g_points.points)
				peak_indices.push_back(static_cast<int>(p));
		}

		peak_times.resize(peak_indices.size());
		for (size_t k = 0; k < peak_indices.size(); ++k)
			peak_times[k] = static_cast<float>(peak_indices[k] * DT + WINDOW_SEC * iteration);
	}

	const bool display_window_changed = HasDisplayWindowChanged(grid_id, iteration);

	// arc modban csak 6 valodi csatorna van; a tobbit nem rajzoljuk ki.
	const std::shared_ptr<const ChannelProfile> profile = CurrentProfile();
	const int active = std::max(1, std::min(profile->active_count, 8));
	const int rows = (active + CHANNEL_GRID_COLS - 1) / CHANNEL_GRID_COLS;

	if (ImPlot::BeginSubplots(grid_id, rows, CHANNEL_GRID_COLS, ImVec2(-1, -1), CHANNEL_GRID_FLAGS))
	{
		for (int ch = 0; ch < active; ++ch)
		{
			const std::string plot_title = profile->names[ch];

			SetupNextPlotView(display_window_changed);
			if (ImPlot::BeginPlot(plot_title.c_str(), ImVec2(), PLOT_FLAGS))
			{
				SetupSignalAxes("sec", y_label, local_data[ch], iteration, local_index);
				ImPlot::SetNextLineStyle(SIGNAL_LINE_COLOR, SIGNAL_LINE_WEIGHT);
				ImPlot::PlotLine(plot_title.c_str(), local_data[ch].data(), (int)local_data[ch].size(),
					// SkipNaN NELKUL: az ImPlot alapbol hianyzo adatkent, azaz
					// szakadaskent rajzolja a NaN-t - pont ezt akarjuk a varratnal.
					// A SkipNaN epp az ellenkezoje: atugrana rajtuk es osszekotne.
					DT, WINDOW_SEC * iteration, ImPlotItemFlags_NoLegend);

				PlotWriteCursor(local_index, iteration);

				if (with_alpha_peaks && !peak_times.empty())
				{
					std::vector<float> point_positions;
					point_positions.reserve(peak_indices.size());
					for (int idx : peak_indices)
					{
						if (idx >= 0 && idx < (int)local_data[ch].size())
							point_positions.push_back(local_data[ch][idx]);
					}

					if (peak_times.size() == point_positions.size())
						ImPlot::PlotScatter("detected alpha waves", peak_times.data(),
							point_positions.data(), (int)point_positions.size());
				}

				ImPlot::EndPlot();
			}
		}

		ImPlot::EndSubplots();
	}
}

// Occipitalis alpha RMS (CH6-CH7-CH8 atlaga).
// Az RMS-t NEM itt szamoljuk: az akvizicios szal irja mintankent a korpufferbe,
// ugyanugy, mint a theta/beta aranyt. Itt csak kimasoljuk es kirajzoljuk.
static void DrawOccipitalAlpha()
{
	std::vector<double> alpha_rms;
	int local_index = 0;
	int iteration = 0;
	{
		std::lock_guard<std::mutex> lock(g_alpha_rms.mtx);
		alpha_rms = g_alpha_rms.points;
	}
	{
		std::lock_guard<std::mutex> int_lock(g_int.mtx);
		local_index = g_int.integer;
	}
	{
		std::lock_guard<std::mutex> disp_lock(g_disp_iteration.mtx);
		iteration = g_disp_iteration.integer;
	}

	const std::shared_ptr<const ChannelProfile> profile = CurrentProfile();

	if (profile->is_central_mu)
	{
		// A kiosztas feltetelezes, ezert a nezetben is jelezzuk.
		ImGui::TextColored(ImVec4(1.0f, 0.75f, 0.3f, 1.0f),
			"arc: nincs occipitalis elektroda - kozponti mu (%s), a kiosztas felteteles",
			profile->JoinNames(profile->alpha_channels).c_str());
	}

	SetupNextPlotView(HasDisplayWindowChanged("##occ_alpha_tab", iteration));
	if (ImPlot::BeginPlot(profile->alpha_plot_title.c_str(), ImVec2(-1, -1), PLOT_FLAGS))
	{
		// A csucs itt az eredmeny resze, nem mutermek: nem vagjuk le.
		SetupSignalAxes("sec", "uV", alpha_rms, iteration, local_index, AxisScaling::Full);
		ImPlot::SetNextLineStyle(SIGNAL_LINE_COLOR, SIGNAL_LINE_WEIGHT);
		ImPlot::PlotLine("RMS", alpha_rms.data(), (int)alpha_rms.size(),
			DT, WINDOW_SEC * iteration, ImPlotItemFlags_NoLegend);
		PlotWriteCursor(local_index, iteration);
		ImPlot::EndPlot();
	}
}

// ---------------------------------------------------------------------------
// Spektrum-ful: csatornankent a nyers es az eloszurt jel amplitudospektruma.
// Ezen ellenorizheto, hogy a zavar tenyleg 50 Hz-es-e, es hogy a notch kivette-e.
//
// Az FFT draga, ezert nem minden kepkockaban szamolunk ujra (lasd
// SPECTRUM_REFRESH_SEC), es a puffereket a zar alatt csak kimasoljuk - maga az
// FFT mar zar nelkul fut, a DrawChannelGrid mintajara.
// ---------------------------------------------------------------------------
static constexpr double SPECTRUM_REFRESH_SEC = 0.25;   // kb. 4 Hz-cel frissul
static constexpr double SPECTRUM_MAX_HZ = 100.0;
static constexpr float SPECTRUM_FLOOR = 1e-3f;         // log skalan a nulla nem abrazolhato

// Hann-ablakos amplitudospektrum zero-padding nelkul, a find_band_f mintajara.
static void ComputeSpectrum(const std::vector<float>& data, double fs,
	std::vector<double>& out_freq, std::vector<double>& out_amplitude)
{
	out_freq.clear();
	out_amplitude.clear();

	const int n = (int)data.size();
	if (n < 16 || fs <= 0.0)
		return;

	kiss_fft_cfg cfg = kiss_fft_alloc(n, false, nullptr, nullptr);
	if (!cfg)
		return;

	std::vector<kiss_fft_cpx> in(n);
	std::vector<kiss_fft_cpx> out(n);

	double window_sum = 0.0;
	for (int i = 0; i < n; ++i)
	{
		const double w = 0.5 * (1.0 - std::cos(2.0 * PI * i / (n - 1)));
		window_sum += w;
		in[i].r = (float)(data[i] * w);
		in[i].i = 0.0f;
	}

	kiss_fft(cfg, in.data(), out.data());
	free(cfg);

	const double resolution = fs / n;
	const int max_bin = std::min(n / 2, (int)(SPECTRUM_MAX_HZ / resolution) + 1);

	// Egyoldalas amplitudo, az ablak altal okozott csillapitas korrigalasaval.
	const double scale = (window_sum > 0.0) ? (2.0 / window_sum) : 0.0;

	out_freq.reserve(max_bin);
	out_amplitude.reserve(max_bin);
	for (int i = 1; i < max_bin; ++i)   // a 0. bin a maradek DC, nem erdekes
	{
		const double magnitude = std::sqrt((double)out[i].r * out[i].r + (double)out[i].i * out[i].i);
		out_freq.push_back(i * resolution);
		out_amplitude.push_back(std::max((double)SPECTRUM_FLOOR, magnitude * scale));
	}
}

static void DrawSpectrum()
{
	// Kepkockak kozott megorzott eredmeny: az FFT csak ritkan fut ujra.
	static std::array<std::vector<double>, 8> raw_amplitude;
	static std::array<std::vector<double>, 8> pre_amplitude;
	static std::vector<double> frequency;
	static double last_update = -1.0;
	static float last_fs = 0.0f;

	const double now = ImGui::GetTime();
	if (last_update < 0.0 || (now - last_update) >= SPECTRUM_REFRESH_SEC || last_fs != FS)
	{
		last_update = now;
		last_fs = FS;

		std::array<std::vector<float>, 8> raw_data;
		std::array<std::vector<float>, 8> pre_data;
		{
			std::lock_guard<std::mutex> lock(g_data_raw.mtx);
			for (int ch = 0; ch < 8; ++ch)
				raw_data[ch] = g_data_raw.data[ch];
		}
		{
			std::lock_guard<std::mutex> lock(g_data_pre.mtx);
			for (int ch = 0; ch < 8; ++ch)
				pre_data[ch] = g_data_pre.data[ch];
		}

		// A nyers jelbol a DC-t levonjuk, kulonben az elso binek mindent elnyomnanak.
		RemoveChannelMean(raw_data);

		std::vector<double> freq_tmp;
		for (int ch = 0; ch < 8; ++ch)
		{
			ComputeSpectrum(raw_data[ch], FS, freq_tmp, raw_amplitude[ch]);
			if (ch == 0)
				frequency = freq_tmp;

			ComputeSpectrum(pre_data[ch], FS, freq_tmp, pre_amplitude[ch]);
		}
	}

	if (frequency.empty())
	{
		ImGui::TextDisabled("Spektrum: meg nincs eleg adat.");
		return;
	}

	const double max_hz = std::min((double)FS * 0.5, SPECTRUM_MAX_HZ);

	const std::shared_ptr<const ChannelProfile> profile = CurrentProfile();
	const int active = std::max(1, std::min(profile->active_count, 8));
	const int rows = (active + CHANNEL_GRID_COLS - 1) / CHANNEL_GRID_COLS;

	if (ImPlot::BeginSubplots("##spectrum_grid", rows, CHANNEL_GRID_COLS,
		ImVec2(-1, -1), ImPlotSubplotFlags_LinkAllX | ImPlotSubplotFlags_NoMenus))
	{
		for (int ch = 0; ch < active; ++ch)
		{
			const std::string plot_title = profile->names[ch];

			// Itt szandekosan nincs NoInputs: a spektrumon hasznos a nagyitas.
			if (ImPlot::BeginPlot(plot_title.c_str(), ImVec2(), ImPlotFlags_NoMenus))
			{
				ImPlot::SetupAxes("Hz", "microV", ImPlotAxisFlags_None, ImPlotAxisFlags_AutoFit);
				ImPlot::SetupAxisScale(ImAxis_Y1, ImPlotScale_Log10);
				ImPlot::SetupAxisLimits(ImAxis_X1, 0.0, max_hz, ImPlotCond_Once);

				// Alfa-sav (8-12 Hz) jelolese, hogy legyen vizualis tampont.
				const double alpha_band[] = { (double)f_alpha_low, (double)f_alpha_high };
				ImPlot::SetNextLineStyle(ImVec4(0.45f, 0.85f, 0.45f, 0.45f), 1.0f);
				ImPlot::PlotInfLines("alpha", alpha_band, 2, ImPlotItemFlags_NoLegend);

				// Halozati frekvencia es felharmonikusa.
				double mains[PRE_MAX_NOTCH];
				int mains_count = 0;
				for (int k = 1; k <= PRE_MAX_NOTCH; ++k)
				{
					const double f = 50.0 * k;
					if (f < max_hz)
						mains[mains_count++] = f;
				}
				if (mains_count > 0)
				{
					ImPlot::SetNextLineStyle(ImVec4(0.9f, 0.5f, 0.3f, 0.45f), 1.0f);
					ImPlot::PlotInfLines("mains", mains, mains_count, ImPlotItemFlags_NoLegend);
				}

				if (!raw_amplitude[ch].empty())
				{
					ImPlot::SetNextLineStyle(ImVec4(0.55f, 0.6f, 0.7f, 1.0f), 1.5f);
					ImPlot::PlotLine("raw", frequency.data(), raw_amplitude[ch].data(),
						(int)std::min(frequency.size(), raw_amplitude[ch].size()));
				}
				if (!pre_amplitude[ch].empty())
				{
					ImPlot::SetNextLineStyle(SIGNAL_LINE_COLOR, 1.5f);
					ImPlot::PlotLine("filtered", frequency.data(), pre_amplitude[ch].data(),
						(int)std::min(frequency.size(), pre_amplitude[ch].size()));
				}

				ImPlot::EndPlot();
			}
		}

		ImPlot::EndSubplots();
	}
}

// Armband: csatornankenti pillanatnyi RMS oszlopdiagramon. Okolszoritasnal az
// erintett csatornak lathatoan kilengenek, lazitasra visszaesnek.
static void DrawEmgActivation()
{
	std::array<float, 8> level{};
	int local_index = 0;

	{
		std::lock_guard<std::mutex> int_lock(g_int.mtx);
		local_index = g_int.integer;
	}
	{
		std::lock_guard<std::mutex> lock(g_data_emg_rms.mtx);
		for (int ch = 0; ch < 8; ++ch)
		{
			const std::vector<float>& channel = g_data_emg_rms.data[ch];
			if (!channel.empty())
			{
				// A write-kurzor elotti minta a legfrissebb lezart ertek.
				const int index = (local_index > 0) ? (local_index - 1) : ((int)channel.size() - 1);
				level[ch] = channel[index];
			}
		}
	}

	static const char* const kChannelLabels[] = { "Ch1", "Ch2", "Ch3", "Ch4", "Ch5", "Ch6", "Ch7", "Ch8" };
	static const double kPositions[] = { 0, 1, 2, 3, 4, 5, 6, 7 };

	if (ImPlot::BeginPlot("EMG activation (RMS per channel)", ImVec2(-1, -1), PLOT_FLAGS))
	{
		ImPlot::SetupAxes("channel", "microV RMS", ImPlotAxisFlags_None, ImPlotAxisFlags_AutoFit);
		ImPlot::SetupAxisTicks(ImAxis_X1, kPositions, 8, kChannelLabels);
		ImPlot::SetupAxisLimits(ImAxis_X1, -0.5, 7.5, ImPlotCond_Always);
		ImPlot::PlotBars("RMS", level.data(), 8, 0.6, 0.0, ImPlotItemFlags_NoLegend);
		ImPlot::EndPlot();
	}
}

// Theta/beta teljesitmenyarany (CH1, CH3, CH5).
static void DrawThetaBetaRatio()
{
	std::vector<double> local_ratio;
	int local_index = 0;
	int iteration = 0;
	{
		std::lock_guard<std::mutex> ratio_lock(g_theta_beta_ratio.mtx);
		local_ratio = g_theta_beta_ratio.points;
	}
	{
		std::lock_guard<std::mutex> int_lock(g_int.mtx);
		local_index = g_int.integer;
	}
	{
		std::lock_guard<std::mutex> disp_lock(g_disp_iteration.mtx);
		iteration = g_disp_iteration.integer;
	}

	SetupNextPlotView(HasDisplayWindowChanged("##theta_beta_tab", iteration));
	const std::shared_ptr<const ChannelProfile> profile = CurrentProfile();

	if (ImPlot::BeginPlot(profile->ratio_plot_title.c_str(), ImVec2(-1, -1), PLOT_FLAGS))
	{
		SetupSignalAxes("sec", "theta/beta", local_ratio, iteration, local_index, AxisScaling::Full);
		ImPlot::SetNextLineStyle(SIGNAL_LINE_COLOR, SIGNAL_LINE_WEIGHT);
		ImPlot::PlotLine("Theta/Beta", local_ratio.data(), (int)local_ratio.size(),
			DT, WINDOW_SEC * iteration, ImPlotItemFlags_NoLegend);
		PlotWriteCursor(local_index, iteration);
		ImPlot::EndPlot();
	}
}

// A rogzites sajat kis kerete, a fo ablak folott.
// ---------------------------------------------------------------------------
// Review nezet.
//
// Ket dologban ter el az elo nezettol: az egesz felvetel lathato (nem csak egy
// ablaknyi), es a pan/zoom engedelyezett (nincs ImPlotFlags_NoInputs). Az X
// tengelyt nem auto-fit-eljuk, mert az minden kepkockan elvenne a kezi nezetet;
// az Y-t igen, igy nagyitaskor a fuggoleges skala a lathato reszhez igazodik.
// ---------------------------------------------------------------------------
static constexpr ImPlotFlags REVIEW_PLOT_FLAGS = ImPlotFlags_NoMenus;

// A LinkAllX csak egy subplot-racson belul kot ossze; itt minden review plot a
// SetupAxisLinks-en keresztul ugyanarra a ket valtozora hivatkozik, igy az
// idotartomany a fulek kozott is kozos marad (a Raw fulon beallitott nagyitas
// az Alpha fulon is ervenyes). A ketto egyutt osszeakadna, ezert a LinkAllX-et
// itt nem hasznaljuk.
static constexpr ImPlotSubplotFlags REVIEW_GRID_FLAGS = ImPlotSubplotFlags_NoMenus;
static constexpr int REVIEW_MAX_POINTS = 4000;   // nagysagrendileg a plot szelessege pixelben
static constexpr int REVIEW_MAX_MARKERS = 3000;  // ennel tobb csucsjeloles amugy is olvashatatlan

// Csak a lathato tartomanyt rajzolja, es ha az tul suru, ritkitva. Enelkul egy
// oras felvetelnel kepkockankent tobb millio pontot iteralnank vegig. A ritkitas
// kizoomolva elrejthet egy-egy tuskét - ranagyitva a teljes felbontas latszik.
template <typename T>
static void PlotVisibleRange(const char* label, const std::vector<T>& data, double dt)
{
	if (data.size() < 2)
		return;

	const ImPlotRect limits = ImPlot::GetPlotLimits();
	const int count = (int)data.size();

	int begin = (int)std::floor(limits.X.Min / dt) - 1;
	int end = (int)std::ceil(limits.X.Max / dt) + 2;
	begin = std::max(0, std::min(begin, count));
	end = std::max(begin, std::min(end, count));

	const int visible = end - begin;
	if (visible < 2)
		return;

	const int stride = std::max(1, visible / REVIEW_MAX_POINTS);
	ImPlot::PlotLine(label, data.data() + begin, visible / stride,
		dt * stride, (double)begin * dt, ImPlotItemFlags_NoLegend,
		0, (int)(stride * sizeof(T)));
}

// A review-ben a lathato szakaszra szamolunk robusztus Y-tartomanyt. A bemenet
// itt nem korpuffer, hanem a teljes felvetel, ezert a lathato indextartomanyt az
// osszekotott X-hatarokbol allitjuk elo - ugyanugy, ahogy a rajzolas teszi -, es
// ugyanazzal a ritkitassal mintavetelezunk. Igy egy oras felvetelnel sem kerul
// tobbe a szamitas, mint a kirajzolas.
template <typename T>
static void SetupReviewAxes(const char* y_label, const std::vector<T>& data,
	double dt, double* x_min, double* x_max,
	AxisScaling scaling = AxisScaling::Robust)
{
	double lo = 0.0;
	double hi = 0.0;
	bool fixed_y = false;

	const int count = (int)data.size();
	if (count >= 2)
	{
		int begin = (int)std::floor(*x_min / dt) - 1;
		int end = (int)std::ceil(*x_max / dt) + 2;
		begin = std::max(0, std::min(begin, count));
		end = std::max(begin, std::min(end, count));

		const int visible = end - begin;
		if (visible >= 2)
		{
			const int stride = std::max(1, visible / REVIEW_MAX_POINTS);
			fixed_y = ComputeAxisRange(scaling, data, begin, end, stride, lo, hi);
		}
	}

	ImPlot::SetupAxes("sec", y_label, ImPlotAxisFlags_None,
		fixed_y ? ImPlotAxisFlags_None : ImPlotAxisFlags_AutoFit);

	// Az ImPlot innen olvassa a tartomanyt, es a felhasznalo gorgetese/nagyitasa
	// utan ide is irja vissza.
	ImPlot::SetupAxisLinks(ImAxis_X1, x_min, x_max);

	if (fixed_y)
		ImPlot::SetupAxisLimits(ImAxis_Y1, lo, hi, ImPlotCond_Always);
}

static void DrawReviewChannelGrid(const char* grid_id, const Recording& rec,
	const std::array<std::vector<float>, 8>& data, const char* y_label,
	bool show_alpha_peaks, double* x_min, double* x_max)
{
	const double dt = 1.0 / (double)rec.sampling_rate;

	// A felvetel sajat profilja dont: arc-felvetelnel 6 csatorna, 3x2-es racs.
	const int active = std::max(1, std::min(rec.profile.active_count, 8));
	const int rows = (active + CHANNEL_GRID_COLS - 1) / CHANNEL_GRID_COLS;

	if (ImPlot::BeginSubplots(grid_id, rows, CHANNEL_GRID_COLS, ImVec2(-1, -1), REVIEW_GRID_FLAGS))
	{
		for (int ch = 0; ch < active; ++ch)
		{
			const std::string plot_title = rec.profile.names[ch];

			if (ImPlot::BeginPlot(plot_title.c_str(), ImVec2(), REVIEW_PLOT_FLAGS))
			{
				SetupReviewAxes(y_label, data[ch], dt, x_min, x_max);

				ImPlot::SetNextLineStyle(SIGNAL_LINE_COLOR, SIGNAL_LINE_WEIGHT);
				PlotVisibleRange(plot_title.c_str(), data[ch], dt);

				if (show_alpha_peaks && !rec.alpha_peak_times.empty())
				{
					const ImPlotRect limits = ImPlot::GetPlotLimits();
					std::vector<double> xs;
					std::vector<double> ys;

					for (double t : rec.alpha_peak_times)
					{
						if (t < limits.X.Min || t > limits.X.Max)
							continue;

						const size_t idx = (size_t)(t * (double)rec.sampling_rate);
						if (idx < data[ch].size())
						{
							xs.push_back(t);
							ys.push_back((double)data[ch][idx]);
						}

						if (xs.size() > (size_t)REVIEW_MAX_MARKERS)
							break;
					}

					if (!xs.empty() && xs.size() <= (size_t)REVIEW_MAX_MARKERS)
						ImPlot::PlotScatter("detected alpha waves", xs.data(), ys.data(), (int)xs.size());
				}

				ImPlot::EndPlot();
			}
		}

		ImPlot::EndSubplots();
	}
}

template <typename T>
static void DrawReviewSinglePlot(const char* plot_title, const char* y_label,
	const std::vector<T>& data, double sampling_rate, double* x_min, double* x_max)
{
	if (ImPlot::BeginPlot(plot_title, ImVec2(-1, -1), REVIEW_PLOT_FLAGS))
	{
		// Ezt a ket gorbet (alfa/mu RMS, theta/beta arany) a Full skalazas kapja:
		// a kiugrasok a felvetel reszei, nem mutermekek.
		SetupReviewAxes(y_label, data, 1.0 / sampling_rate, x_min, x_max, AxisScaling::Full);

		ImPlot::SetNextLineStyle(SIGNAL_LINE_COLOR, SIGNAL_LINE_WEIGHT);
		PlotVisibleRange(plot_title, data, 1.0 / sampling_rate);

		ImPlot::EndPlot();
	}
}

class MyApp : public App
{
public:
	MyApp() = default;
	~MyApp() = default;

	void StartUp()
	{
		const std::string default_path = DEFAULT_CSV_FILE_PATH;
		const size_t copied = default_path.copy(csv_path, sizeof(csv_path) - 1);
		csv_path[copied] = '\0';
	}

	void Update()
	{
		// 1. Show the big demo window (Most of the sample code is in ImGui::ShowDemoWindow()! You can browse its code to learn more about Dear ImGui!).
		if (show_demo_window)
			ImGui::ShowDemoWindow(&show_demo_window);

		const double targetFrameTime = 1.0 / 60.0;

		if (show_main_window)
		{
			DrawStartWindow();
		}
		else if (review_mode)
		{
			DrawReviewWindow();
		}
		else if (evaluate)
		{
			DrawMeasurementWindow();
		}

		std::this_thread::sleep_for(std::chrono::duration<double>(targetFrameTime));
	}

private:
	void DrawStartWindow()
	{
		// Fix nyitomeret (nem auto-magassag), hogy a forrasvalaszto, az utvonalmezo
		// es a ket gomb magyarazata is kifert; a felhasznalo atmeretezese megmarad.
		ImGui::SetNextWindowSize(ImVec2(620.0f, 260.0f), ImGuiCond_FirstUseEver);
		ImGui::Begin("Initialization", &show_main_window);

		// A sorrendnek egyeznie kell a Source enum sorrendjevel.
		static const char* const kSourceNames[] = { "Unicorn", "MindRove", "CSV", "Test signal" };

		int source_index = (int)selected_source;
		ImGui::SetNextItemWidth(220.0f);
		if (ImGui::Combo("Source", &source_index, kSourceNames, IM_ARRAYSIZE(kSourceNames)))
			selected_source = (Source)source_index;

		if (selected_source == Source::CSV)
		{
			ImGui::SetNextItemWidth(-1.0f);
			ImGui::InputText("##csv_path", csv_path, IM_ARRAYSIZE(csv_path));
			ImGui::TextDisabled("A munkakonyvtarhoz kepest relativ ut is jo.");
		}
		else if (selected_source == Source::UNICORN)
		{
			if (ImGui::Button("Scan", ImVec2(90.0f, 0.0f)))
			{
				unicorn_devices = EnumerateUnicornDevices(unicorn_scan_error);
				unicorn_device_index = 0;
			}

			ImGui::SameLine();

			if (!unicorn_devices.empty())
			{
				ImGui::SetNextItemWidth(220.0f);
				const char* current = unicorn_devices[unicorn_device_index].c_str();
				if (ImGui::BeginCombo("Device", current))
				{
					for (int i = 0; i < (int)unicorn_devices.size(); ++i)
					{
						const bool selected = (i == unicorn_device_index);
						if (ImGui::Selectable(unicorn_devices[i].c_str(), selected))
							unicorn_device_index = i;
						if (selected)
							ImGui::SetItemDefaultFocus();
					}
					ImGui::EndCombo();
				}
			}
			else if (!unicorn_scan_error.empty())
			{
				ImGui::TextColored(ImVec4(1.0f, 0.4f, 0.4f, 1.0f), "%s", unicorn_scan_error.c_str());
			}
			else
			{
				ImGui::TextDisabled("Scan: a parositott eszkozok listazasa");
			}
		}
		else if (selected_source == Source::MINDROVE)
		{
			// A ket MindRove eszkoz azonos board ID-val jelentkezik be, ezert a
			// tipust nem tudjuk kitalalni - itt kell megadni.
			static const char* const kDeviceNames[] = { "arc (EEG headset)", "armband (EMG)" };

			int device_index = (int)selected_mindrove_device;
			ImGui::SetNextItemWidth(220.0f);
			if (ImGui::Combo("Device type", &device_index, kDeviceNames, IM_ARRAYSIZE(kDeviceNames)))
				selected_mindrove_device = (MindRoveDevice)device_index;

			ImGui::TextDisabled((selected_mindrove_device == MindRoveDevice::ARMBAND)
				? "EMG: savszures, halozati notch, RMS burkolo"
				: "EEG: alfa/theta/beta elemzes");
		}

		ImGui::Separator();

		if (ImGui::Button("Begin", ImVec2(100.0f, 50.0f)))
		{
			StartAcquisition(selected_source, csv_path, SelectedUnicornSerial(), selected_mindrove_device);
			evaluate = true;
			review_mode = false;
			show_main_window = false;
		}

		// Review: a fajlt nem lejatsszuk, hanem egeszben betoltjuk es
		// szabadon gorgetheto/nagyithato formaban megmutatjuk.
		if (selected_source == Source::CSV)
		{
			ImGui::SameLine();
			if (ImGui::Button("Review", ImVec2(100.0f, 50.0f)))
			{
				StopAcquisition();
				StartReview(csv_path);
				review_mode = true;
				evaluate = false;
				show_main_window = false;
			}
			ImGui::SameLine();
			ImGui::TextDisabled("Begin = lejatszas valos idoben\nReview = teljes felvetel, gorgetheto");
		}

		const std::string error = CurrentError();
		if (!error.empty())
			ImGui::TextColored(ImVec4(1.0f, 0.4f, 0.4f, 1.0f), "%s", error.c_str());

		ImGui::End();
	}

	// Betoltott felvetel megjelenitese: ugyanazok a fulek, de az egesz felvetelre
	// es szabad pan/zoom-mal.
	void DrawReviewWindow()
	{
		const ImGuiViewport* viewport = ImGui::GetMainViewport();
		ImGui::SetNextWindowPos(viewport->WorkPos);
		ImGui::SetNextWindowSize(viewport->WorkSize);

		ImGui::Begin("EEG review", nullptr,
			ImGuiWindowFlags_NoTitleBar | ImGuiWindowFlags_NoResize | ImGuiWindowFlags_NoMove |
			ImGuiWindowFlags_NoCollapse | ImGuiWindowFlags_NoBringToFrontOnFocus |
			ImGuiWindowFlags_NoNavFocus);

		if (ImGui::Button("New session", ImVec2(120.0f, 0.0f)))
		{
			StopReview();
			last_reviewed = nullptr;
			review_mode = false;
			show_main_window = true;
		}
		ImGui::SameLine();

		if (g_review_loading.load())
		{
			ImGui::TextDisabled("Loading recording...");
			ImGui::End();
			return;
		}

		const std::shared_ptr<const Recording> rec = CurrentReview();
		if (!rec)
		{
			const std::string error = CurrentReviewError();
			ImGui::TextColored(ImVec4(1.0f, 0.4f, 0.4f, 1.0f), "%s",
				error.empty() ? "No recording loaded" : error.c_str());
			ImGui::End();
			return;
		}

		if (rec->mode == SignalMode::EMG)
		{
			ImGui::TextDisabled("%s   %.1f s   fs: %.0f Hz   %llu samples   device: %s (EMG)",
				RecordingFileName(rec->path).c_str(), rec->DurationSec(), rec->sampling_rate,
				(unsigned long long)rec->SampleCount(),
				rec->device.empty() ? "?" : rec->device.c_str());
		}
		else
		{
			ImGui::TextDisabled("%s   %.1f s   fs: %.0f Hz   %llu samples   %llu alpha peaks",
				RecordingFileName(rec->path).c_str(), rec->DurationSec(), rec->sampling_rate,
				(unsigned long long)rec->SampleCount(),
				(unsigned long long)rec->alpha_peak_times.size());
		}

		// A kapcsolok a betolteskori allast tukrozik; atallitasuk utan ujra kell
		// tolteni a felvetelt, ezert itt kiirjuk, mivel keszult.
		ImGui::SameLine();
		ImGui::TextDisabled("pre: HP %s, notch %s, CAR %s",
			rec->pre_highpass ? "on" : "off",
			rec->pre_notch ? "on" : "off",
			rec->pre_car ? "on" : "off");

		ImGui::SameLine();
		const bool fit_pressed = ImGui::Button("Fit", ImVec2(70.0f, 0.0f));
		ImGui::SameLine();
		ImGui::TextDisabled("huzas = gorgetes, goergo = nagyitas");

		// Uj felvetelnel egyszer a teljes hosszra allunk, utana a felhasznaloe a nezet.
		// A kozos idotartomanyt uj felvetelnel es a Fit gombra allitjuk vissza a
		// teljes hosszra; kozben az ImPlot irja, ahogy gorgetsz/nagyitasz.
		const bool new_recording = (rec.get() != last_reviewed);
		last_reviewed = rec.get();
		if (fit_pressed || new_recording)
		{
			review_x_min = rec->ViewStartSec();
			review_x_max = rec->DurationSec();
		}

		ImGui::Separator();

		if (ImGui::BeginTabBar("##review_views"))
		{
			if (ImGui::BeginTabItem("Raw"))
			{
				DrawReviewChannelGrid("##rv_raw", *rec, rec->raw, "microV (DC removed)", false, &review_x_min, &review_x_max);
				ImGui::EndTabItem();
			}
			if (ImGui::BeginTabItem("Filtered"))
			{
				DrawReviewChannelGrid("##rv_pre", *rec, rec->filtered, "microV (pre-filtered)", false, &review_x_min, &review_x_max);
				ImGui::EndTabItem();
			}

			if (rec->mode == SignalMode::EMG)
			{
				if (ImGui::BeginTabItem("EMG filtered"))
				{
					DrawReviewChannelGrid("##rv_emg_filt", *rec, rec->emg_filtered, "microV", false, &review_x_min, &review_x_max);
					ImGui::EndTabItem();
				}
				if (ImGui::BeginTabItem("EMG RMS envelope"))
				{
					DrawReviewChannelGrid("##rv_emg_rms", *rec, rec->emg_rms, "microV RMS", false, &review_x_min, &review_x_max);
					ImGui::EndTabItem();
				}
			}
			else
			{
				// Ugyanaz a sorrend, mint az elo nezetben: novekvo frekvencia.
				if (ImGui::BeginTabItem("Delta 0.5-4 Hz"))
				{
					DrawReviewChannelGrid("##rv_delta", *rec, rec->delta, "microV", false, &review_x_min, &review_x_max);
					ImGui::EndTabItem();
				}
				if (ImGui::BeginTabItem("Theta 4-7 Hz"))
				{
					DrawReviewChannelGrid("##rv_theta", *rec, rec->theta, "microV", false, &review_x_min, &review_x_max);
					ImGui::EndTabItem();
				}
				if (ImGui::BeginTabItem("Alpha 8-12 Hz"))
				{
					DrawReviewChannelGrid("##rv_alpha", *rec, rec->alpha, "microV", true, &review_x_min, &review_x_max);
					ImGui::EndTabItem();
				}
				if (ImGui::BeginTabItem("Beta 13-30 Hz"))
				{
					DrawReviewChannelGrid("##rv_beta", *rec, rec->beta, "microV", false, &review_x_min, &review_x_max);
					ImGui::EndTabItem();
				}
				if (ImGui::BeginTabItem("Gamma 30-45 Hz"))
				{
					DrawReviewChannelGrid("##rv_gamma", *rec, rec->gamma, "microV", false, &review_x_min, &review_x_max);
					ImGui::EndTabItem();
				}
				// A felvetel sajat profilja adja a ful es a plot cimet.
				if (ImGui::BeginTabItem(rec->profile.alpha_label.c_str()))
				{
					DrawReviewSinglePlot(rec->profile.alpha_plot_title.c_str(), "uV",
						rec->occipital_rms, (double)rec->sampling_rate, &review_x_min, &review_x_max);
					ImGui::EndTabItem();
				}
				if (ImGui::BeginTabItem("Theta/Beta Ratio"))
				{
					DrawReviewSinglePlot(rec->profile.ratio_plot_title.c_str(), "theta/beta",
						rec->ratio, (double)rec->sampling_rate, &review_x_min, &review_x_max);
					ImGui::EndTabItem();
				}
			}

			ImGui::EndTabBar();
		}

		ImGui::End();
	}

	// Egyetlen, a kepernyot kitolto ablak: felul allapotsor, alatta savonkenti fulek.
	// Minden fulon ugyanaz a CHANNEL_GRID_ROWS x CHANNEL_GRID_COLS csatornaracs.
	void DrawMeasurementWindow()
	{
		const ImGuiViewport* viewport = ImGui::GetMainViewport();
		ImGui::SetNextWindowPos(viewport->WorkPos);
		ImGui::SetNextWindowSize(viewport->WorkSize);

		ImGui::Begin("EEG", nullptr,
			ImGuiWindowFlags_NoTitleBar | ImGuiWindowFlags_NoResize | ImGuiWindowFlags_NoMove |
			ImGuiWindowFlags_NoCollapse | ImGuiWindowFlags_NoBringToFrontOnFocus |
			ImGuiWindowFlags_NoNavFocus);

		const Source source = CurrentSource();
		const bool acquiring = g_acq_running.load();
		const bool paused = g_acq_paused.load();
		const bool can_pause = SourceSupportsPause(source);
		const RecordingStatus recording = GetRecordingStatus();
		const std::string recording_name = RecordingFileName(recording.path);

		// Bal oldalt valtozatlanul a New session gomb.
		if (ImGui::Button("New session", ImVec2(120.0f, 0.0f)))
		{
			StopAcquisition();
			show_main_window = true;
			evaluate = false;
		}

		ImGui::SameLine();
		ImGui::TextDisabled("source: %s   fs: %.0f Hz   window: %.1f s",
			SourceName(source), FS, WINDOW_SEC);

		// Munkamenet allapota.
		ImGui::SameLine();
		if (!acquiring)
		{
			const std::string error = CurrentError();
			if (error.empty())
				ImGui::TextDisabled("[stopped]");
			else
				ImGui::TextColored(ImVec4(1.0f, 0.4f, 0.4f, 1.0f), "%s", error.c_str());
		}
		else if (paused)
		{
			ImGui::TextDisabled("[paused]");
		}
		else
		{
			ImGui::TextDisabled("[running]");
		}

		// Rogzites allapota (korabban kulon Recording ablak volt).
		ImGui::SameLine();
		ImGui::TextDisabled("|");
		ImGui::SameLine();
		if (recording.active)
		{
			const double seconds = (recording.sampling_rate > 0.0f)
				? (double)recording.sample_count / (double)recording.sampling_rate
				: 0.0;
			ImGui::TextColored(ImVec4(1.0f, 0.3f, 0.3f, 1.0f), "REC %.1f s", seconds);
			ImGui::SameLine();
			ImGui::TextDisabled("%s  (%llu samples)", recording_name.c_str(), recording.sample_count);
		}
		else if (recording_name.empty())
		{
			ImGui::TextDisabled("rec -> %s", RECORD_DIR);
		}
		else
		{
			ImGui::TextDisabled("last: %s  (%llu samples)", recording_name.c_str(), recording.sample_count);
		}

		// Eloszures kapcsoloi. A szurok futnak akkor is, ha ki vannak kapcsolva,
		// ezert az atkapcsolas nem okoz tranzienst.
		ImGui::SameLine();
		ImGui::TextDisabled("|");
		ImGui::SameLine();
		bool highpass = g_pre_highpass.load();
		if (ImGui::Checkbox("HP 1 Hz", &highpass))
			g_pre_highpass.store(highpass);
		ImGui::SameLine();
		bool notch = g_pre_notch.load();
		if (ImGui::Checkbox("Notch 50 Hz", &notch))
			g_pre_notch.store(notch);
		ImGui::SameLine();
		bool car = g_pre_car.load();
		if (ImGui::Checkbox("CAR", &car))
			g_pre_car.store(car);

		// Media-gombok a jobb felso sarokban: play/pause, stop, record.
		const float spacing = ImGui::GetStyle().ItemSpacing.x;
		const float group_width = MEDIA_BUTTON_SIZE * 3.0f + spacing * 2.0f;
		ImGui::SameLine(ImGui::GetContentRegionMax().x - group_width);

		// A bal oldali gomb harom allapotu, a media-lejatszok logikaja szerint:
		//   fut es nincs szunet -> Pause
		//   fut es szunetel     -> Continue
		//   nem fut             -> ujrainditas az elejerol
		if (!acquiring)
		{
			const char* restart_tip = can_pause ? "Replay from the beginning" : "Start session again";
			if (MediaButton("##play", MediaIcon::Play, true, restart_tip))
				StartAcquisition(CurrentSource(), CurrentCsvPath(), CurrentUnicornSerial(), CurrentMindRoveDevice());
		}
		else if (paused)
		{
			if (MediaButton("##play", MediaIcon::Play, can_pause, "Continue"))
				g_acq_paused.store(false);
		}
		else
		{
			const char* pause_tip = can_pause
				? "Pause"
				: "Elo eszkoznel nincs szunet - hasznald a Stop-ot";
			if (MediaButton("##pause", MediaIcon::Pause, can_pause, pause_tip))
				g_acq_paused.store(true);
		}

		ImGui::SameLine();
		if (MediaButton("##stop", MediaIcon::Stop, acquiring, "Stop session"))
			StopAcquisition();

		ImGui::SameLine();
		if (recording.active)
		{
			if (MediaButton("##rec", MediaIcon::RecordStop, true, "Stop recording"))
				StopRecording();
		}
		else
		{
			if (MediaButton("##rec", MediaIcon::Record, true, "Start recording"))
				StartRecording();
		}

		ImGui::Separator();

		const bool emg_mode = (g_signal_mode.load() == SignalMode::EMG);

		if (ImGui::BeginTabBar("##views"))
		{
			if (ImGui::BeginTabItem("Raw"))
			{
				DrawChannelGrid("##raw_grid", g_data_raw, "microV (DC removed)", true, false);
				ImGui::EndTabItem();
			}
			if (ImGui::BeginTabItem("Filtered"))
			{
				DrawChannelGrid("##pre_grid", g_data_pre, "microV (pre-filtered)", false, false);
				ImGui::EndTabItem();
			}
			if (ImGui::BeginTabItem("Spectrum"))
			{
				DrawSpectrum();
				ImGui::EndTabItem();
			}

			if (emg_mode)
			{
				if (ImGui::BeginTabItem("EMG filtered"))
				{
					DrawChannelGrid("##emg_filt_grid", g_data_emg_filtered, "microV", false, false);
					ImGui::EndTabItem();
				}
				if (ImGui::BeginTabItem("EMG RMS envelope"))
				{
					DrawChannelGrid("##emg_rms_grid", g_data_emg_rms, "microV RMS", false, false);
					ImGui::EndTabItem();
				}
				if (ImGui::BeginTabItem("Activation"))
				{
					DrawEmgActivation();
					ImGui::EndTabItem();
				}
			}
			else
			{
				// A savfulek novekvo frekvencia szerint, balrol jobbra.
				if (ImGui::BeginTabItem("Delta 0.5-4 Hz"))
				{
					DrawChannelGrid("##delta_grid", g_data_delta, "microV", false, false);
					ImGui::EndTabItem();
				}
				if (ImGui::BeginTabItem("Theta 4-7 Hz"))
				{
					DrawChannelGrid("##theta_grid", g_data_theta, "microV", false, false);
					ImGui::EndTabItem();
				}
				if (ImGui::BeginTabItem("Alpha 8-12 Hz"))
				{
					DrawChannelGrid("##alpha_grid", g_data, "microV", false, true);
					ImGui::EndTabItem();
				}
				if (ImGui::BeginTabItem("Beta 13-30 Hz"))
				{
					DrawChannelGrid("##beta_grid", g_data_beta, "microV", false, false);
					ImGui::EndTabItem();
				}
				if (ImGui::BeginTabItem("Gamma 30-45 Hz"))
				{
					DrawChannelGrid("##gamma_grid", g_data_gamma, "microV", false, false);
					ImGui::EndTabItem();
				}
				// A ful neve a profilbol: arc-nal "Central mu RMS".
				if (ImGui::BeginTabItem(CurrentProfile()->alpha_label.c_str()))
				{
					DrawOccipitalAlpha();
					ImGui::EndTabItem();
				}
				if (ImGui::BeginTabItem("Theta/Beta Ratio"))
				{
					DrawThetaBetaRatio();
					ImGui::EndTabItem();
				}
			}

			ImGui::EndTabBar();
		}

		ImGui::End();
	}

	bool show_demo_window = false;
	bool show_main_window = true;
	bool evaluate = false;
	bool review_mode = false;
	const Recording* last_reviewed = nullptr;   // uj felvetelnel egyszer teljes hosszra allunk

	// A review fulek kozos idotartomanya. Minden review plot erre a ket valtozora
	// hivatkozik SetupAxisLinks-szel, igy a nagyitas a fulek kozott is megmarad.
	double review_x_min = 0.0;
	double review_x_max = 0.0;

	// Az Initialization ablak valasztasa; a Begin gomb adja at a munkamenetnek.
	Source selected_source = DEFAULT_SOURCE;
	char csv_path[512] = {};

	// MindRove eszkoztipus; a Begin gomb adja at a munkamenetnek.
	MindRoveDevice selected_mindrove_device = MindRoveDevice::ARC;

	// Unicorn eszkozvalasztas (Scan gomb toltl fel).
	std::vector<std::string> unicorn_devices;
	int unicorn_device_index = 0;
	std::string unicorn_scan_error;

	std::string SelectedUnicornSerial() const
	{
		if (unicorn_device_index < 0 || unicorn_device_index >= (int)unicorn_devices.size())
			return std::string();

		return unicorn_devices[unicorn_device_index];
	}
};

// A last_peak_idx a munkamenet allapotabol jon, nem fuggveny-szintu static-bol:
// ujraindulaskor az elozo munkamenet vegen felvett index (pl. 2400) a refrakter
// vizsgalat miatt az uj munkamenet szinte teljes elso ablakaban elnyomna a
// csucsokat.
static bool Find_peak(const std::vector<float>& data, unsigned int idx, int& last_peak_idx, int refractory_samples) {
	float sample = data[idx];
	float sample_minus1;
	float sample_minus2;
	size_t len = data.size();

	if (idx == 0) {
		sample_minus1 = data[len - 1];
		sample_minus2 = data[len - 2];
	}
	else if (idx == 1) {
		sample_minus1 = data[idx - 1];
		sample_minus2 = data[len - 1];
	}
	else {
		sample_minus1 = data[idx - 1];
		sample_minus2 = data[idx - 2];
	}

	const float amplitude_threshold = 10.0f;
	// A refrakter ido a hivotol jon, mintavetelbol szamolva (~48 ms). Korabban
	// fixen 12 minta volt, ami csak 250 Hz-en adott 48 ms-ot; 500 Hz-en 24-et.

	bool is_peak = (sample_minus1 > sample_minus2 &&
		sample_minus1 > sample &&
		std::fabs(sample_minus1) > amplitude_threshold);

	if (!is_peak)
		return false;

	int idx_int = static_cast<int>(idx);
	if (idx_int - last_peak_idx < refractory_samples)
		return false;

	last_peak_idx = idx_int;
	return true;
}

static double find_band_f(const std::vector<float>& ext_data, double fs, double band_low, double band_high, const char* label) {
	const int n_data = (int)ext_data.size();

	if (n_data <= 1) {
		return -1;
	}

	// A Hann-ablakot a VALODI mintakra (n_data) alkalmazzuk, es csak utana
	// egeszitjuk ki nullakkal 4-szeres hosszra. Korabban az ablak a mar kiegeszitett
	// tombre keszult, igy az adat csak az ablak emelkedo negyedet kapta: a
	// spektrum szivargott, es a csucsfrekvencia torzult.
	const int N = n_data * 4;

	// Allocate KISS FFT config
	kiss_fft_cfg cfg = kiss_fft_alloc(N, false, nullptr, nullptr);
	if (!cfg) {
		std::cerr << "Failed to allocate kiss_fft config" << std::endl;
		return 0.0;
	}

	// Prepare input and output buffers (complex); a kiegeszito resz nulla marad
	std::vector<kiss_fft_cpx> in(N, kiss_fft_cpx{ 0.0f, 0.0f });
	std::vector<kiss_fft_cpx> out(N);

	for (int i = 0; i < n_data; i++) {
		const double w = 0.5 * (1.0 - cos(2.0 * PI * i / (n_data - 1)));
		in[i].r = static_cast<float>(ext_data[i] * w);
		in[i].i = 0.0f;
	}

	// Perform FFT
	kiss_fft(cfg, in.data(), out.data());

	// Free config
	free(cfg);

	// Find the bin with max magnitude
	double maxMag = 0.0;
	int maxBin = 0;
	std::cout << "N=" << N << std::endl;
	double freqRes = fs / N;  // frequency resolution (Hz per bin)

	const int margin_low = static_cast<int>(band_low / freqRes);
	const int margin_high = static_cast<int>(band_high / freqRes);

	// find peak in alpha region
	for (int i = margin_low; i < N / 2; ++i) {
		if (i > margin_high)
			break;
		double real = out[i].r;
		double imag = out[i].i;
		double mag = sqrt(real * real + imag * imag);
		if (mag > maxMag) {
			maxMag = mag;
			maxBin = i;
		}
	}

	// Convert bin number to frequency
	double band_f = maxBin * freqRes;
	std::cout << label << " frequency: " << band_f << " Hz" << std::endl;
	return band_f;
}

static double find_alpha_f(const std::vector<float>& ext_data, double fs, double band_low, double band_high) {
	return find_band_f(ext_data, fs, band_low, band_high, "Alpha");
}

static double find_theta_f(const std::vector<float>& ext_data, double fs) {
	return find_band_f(ext_data, fs, 4.0, 7.0, "Theta");
}

static double find_beta_f(const std::vector<float>& ext_data, double fs) {
	return find_band_f(ext_data, fs, 13.0, 30.0, "Beta");
}

static bool TryParseCsvRow(const std::string& line, std::array<float, 8>& sample) {
	std::stringstream ss(line);
	std::string cell;
	std::vector<float> row;

	// Pontosvesszos elvalaszto eseten a fajl jo esellyel olyan gepen keszult, ahol
	// a tizedesjel vesszo (pl. magyar Excel-export). Ilyenkor a "1,009" cellabol a
	// std::stof csendben 1.0-t csinalna: a felvetel elvesztene a tizedesjegyeit
	// ugy, hogy az adat kozben hihetonek latszik.
	const bool semicolon_separated = (line.find(';') != std::string::npos);
	const char delimiter = semicolon_separated ? ';' : ',';

	while (std::getline(ss, cell, delimiter))
	{
		if (semicolon_separated)
			std::replace(cell.begin(), cell.end(), ',', '.');

		if (cell.empty())
			continue;

		try
		{
			size_t consumed = 0;
			const float value = std::stof(cell, &consumed);

			// A cellanak maradek nelkul szamma kell alakulnia. Enelkul minden
			// "szam + szemet" alaku cella eszrevetlenul atmenne, csonkitott
			// ertekkel - nem csak a tizedesvesszos eset.
			while (consumed < cell.size() && std::isspace((unsigned char)cell[consumed]))
				consumed++;

			if (consumed != cell.size())
				return false;

			row.push_back(value);
		}
		catch (const std::exception&)
		{
			return false;
		}
	}

	if (row.size() < sample.size())
		return false;

	for (int i = 0; i < 8; ++i)
		sample[i] = row[i];

	return true;
}

static void InitializeSharedData(SharedData& target)
{
	std::lock_guard<std::mutex> lock(target.mtx);
	for (int ch = 0; ch < 8; ch++)
		target.data[ch].assign(fft_sample_size, 0.0f);
}

static void InitializeSharedVector(SharedVector& target)
{
	std::lock_guard<std::mutex> lock(target.mtx);
	target.points.assign(fft_sample_size, 0.0);
}

// A theta/beta arany szamitasa. Onmagaban nem ir sehova, igy az elo akvizicio es
// a felvetel-visszanezes ugyanazt a kepletet hasznalja.
static double ComputeThetaBetaRatio(
	const std::vector<int>& ratio_channels,
	const std::array<float, 8>& theta_sample,
	const std::array<float, 8>& beta_sample,
	std::vector<double>& theta_power_window,
	std::vector<double>& beta_power_window,
	int& power_window_index,
	int& power_window_count,
	double& theta_power_sum,
	double& beta_power_sum)
{
	double theta_power = 0.0;
	double beta_power = 0.0;
	for (int ch : ratio_channels)
	{
		if (ch < 0 || ch >= 8)
			continue;

		theta_power += theta_sample[ch] * theta_sample[ch];
		beta_power += beta_sample[ch] * beta_sample[ch];
	}

	// Az oszto a lista merete, nem fix 3: arc-nal mas csatornak lehetnek.
	const double channel_count = ratio_channels.empty() ? 1.0 : (double)ratio_channels.size();
	theta_power /= channel_count;
	beta_power /= channel_count;

	theta_power_sum -= theta_power_window[power_window_index];
	beta_power_sum -= beta_power_window[power_window_index];

	theta_power_window[power_window_index] = theta_power;
	beta_power_window[power_window_index] = beta_power;

	theta_power_sum += theta_power;
	beta_power_sum += beta_power;

	power_window_index = (power_window_index + 1) % (int)theta_power_window.size();
	if (power_window_count < (int)theta_power_window.size())
		power_window_count++;

	const double theta_avg_power = theta_power_sum / std::max(1, power_window_count);
	const double beta_avg_power = beta_power_sum / std::max(1, power_window_count);
	return theta_avg_power / (beta_avg_power + 1e-6);
}

// Elo ag: a szamitott aranyt a korpufferbe irja.
static void UpdateThetaBetaRatio(
	const std::vector<int>& ratio_channels,
	const std::array<float, 8>& theta_sample,
	const std::array<float, 8>& beta_sample,
	int output_index,
	std::vector<double>& theta_power_window,
	std::vector<double>& beta_power_window,
	int& power_window_index,
	int& power_window_count,
	double& theta_power_sum,
	double& beta_power_sum)
{
	const double ratio = ComputeThetaBetaRatio(ratio_channels, theta_sample, beta_sample,
		theta_power_window, beta_power_window,
		power_window_index, power_window_count, theta_power_sum, beta_power_sum);

	std::lock_guard<std::mutex> ratio_lock(g_theta_beta_ratio.mtx);
	if (output_index >= 0 && output_index < (int)g_theta_beta_ratio.points.size())
		g_theta_beta_ratio.points[output_index] = ratio;
}

struct AcquisitionState
{
	int iteration = 0;
	bool peak_detected = false;
	bool init_flag = false;
	int phase_counter = -1;
	int phase_shift = 0;
	int last_peak_idx = -1000;   // csucsdetektalas refrakter ideje, munkamenetenkent
	std::atomic<double> alpha_f{ f_alpha_center };
	std::atomic<bool> alpha_thread_running{ false };
	std::array<Iir::Butterworth::BandPass<4>, 8> delta_filters;
	std::array<Iir::Butterworth::BandPass<4>, 8> alpha_filters;
	std::array<Iir::Butterworth::BandPass<4>, 8> theta_filters;
	std::array<Iir::Butterworth::BandPass<4>, 8> beta_filters;
	std::array<Iir::Butterworth::BandPass<4>, 8> gamma_filters;
	std::vector<float> posterior_trace;
	std::vector<float> theta_trace;
	std::vector<float> beta_trace;
	// 1 masodperces teljesitmeny-ablak; a merete a mintavetelbol jon (konstruktor).
	// Korabban fix 250 minta volt: Unicornon 1 s, a 500 Hz-es MindRove-on csak 0.5 s.
	std::vector<double> theta_power_window;
	std::vector<double> beta_power_window;
	int power_window_index = 0;
	int power_window_count = 0;
	double theta_power_sum = 0.0;
	double beta_power_sum = 0.0;

	// Eloszures allapota. A dc_offset a munkamenet elso mintaja csatornankent: a
	// MindRove nyers jele tobb tizezer uV-os DC-vel johet, es enelkul a
	// felulatereszto beallasi tranziense masodpercekig tartana.
	std::array<Iir::Butterworth::HighPass<2>, 8> pre_highpass_filters;
	std::array<std::array<Iir::Butterworth::BandStop<2>, 8>, PRE_MAX_NOTCH> pre_notch_filters;
	int pre_notch_count = 0;
	std::array<float, 8> dc_offset{};
	bool dc_initialized = false;

	// A CAR csak a tenyleges csatornakat atlagolja. Az arc kevesebbet is adhat,
	// mint 8; a nullaval toltott helyek elrontanak az atlagot.
	std::array<bool, 8> active_channels{};

	// EMG (armband) allapot. Csak EMG modban allitjuk be; EEG modban erintetlen
	// marad, hogy az eddigi numerikus viselkedes biztosan ne valtozzon.
	std::array<Iir::Butterworth::BandPass<4>, 8> emg_band_filters;
	std::array<std::array<Iir::Butterworth::BandStop<2>, 8>, EMG_MAX_NOTCH> emg_notch_filters;
	int emg_notch_count = 0;
	std::array<std::vector<float>, 8> emg_rms_history;   // a csuszoablak korpuffere
	std::array<double, 8> emg_rms_sumsq{};               // futo negyzetosszeg
	int emg_rms_window = 1;
	int emg_rms_index = 0;
	int emg_rms_count = 0;

	// A profilt ertek szerint tartjuk, hogy a mintankenti uton ne kelljen zarat
	// venni a globalis profilhoz.
	ChannelProfile profile;

	// A refrakter ido mintaban, a mintavetelbol szamolva. Korabban fixen 12 volt
	// ("kb. 48 ms @ 250 Hz"), ami 500 Hz-en csak 24 ms-ot jelentett.
	int refractory_samples = 12;

	// Az alfa/mu RMS gorgo allapota. Mintankent frissul, mint a theta/beta
	// arany; igy minden pont a sajat idopillanatahoz tartozik.
	std::vector<float> alpha_rms_history;
	double alpha_rms_sumsq = 0.0;
	int alpha_rms_window = 1;
	int alpha_rms_index = 0;
	int alpha_rms_count = 0;

	AcquisitionState(double sampling_rate, int phase_shift_degrees = 0,
		SignalMode mode = SignalMode::EEG,
		const ChannelProfile& channel_profile = ChannelProfile())
		: phase_shift(phase_shift_degrees),
		posterior_trace(fft_sample_size, 0.0f),
		theta_trace(fft_sample_size, 0.0f),
		beta_trace(fft_sample_size, 0.0f),
		profile(channel_profile)
	{
		// A gamma felso elet a Nyquist ala huzzuk: egy alacsonyabb mintaveteli
		// rataju felvetelnel a 45 Hz mar ervenytelen egyutthatokat adna. 250 es
		// 500 Hz-en a teljes 30-45 Hz megmarad.
		const double nyquist = sampling_rate * 0.5;
		const double gamma_high = std::min(f_gamma_high, nyquist * 0.9);
		const double gamma_low = std::min(f_gamma_low, gamma_high * 0.5);
		const double gamma_center = (gamma_low + gamma_high) * 0.5;
		const double gamma_width = gamma_high - gamma_low;

		const double delta_center = (f_delta_low + f_delta_high) * 0.5;
		const double delta_width = f_delta_high - f_delta_low;

		for (int ch = 0; ch < 8; ch++)
		{
			delta_filters[ch].setup(sampling_rate, delta_center, delta_width);
			// arc modban a mu savja szelesebb, mint a klasszikus alfa-e.
			alpha_filters[ch].setup(sampling_rate, profile.alpha_center, profile.alpha_width);
			theta_filters[ch].setup(sampling_rate, f_theta_center, f_theta_width);
			beta_filters[ch].setup(sampling_rate, f_beta_center, f_beta_width);
			gamma_filters[ch].setup(sampling_rate, gamma_center, gamma_width);
		}

		refractory_samples = std::max(1, (int)std::round(0.048 * sampling_rate));

		// Theta/beta teljesitmeny-ablak: 1 s a forras sajat mintavetelevel.
		const int power_window = std::max(1, (int)std::round(sampling_rate));
		theta_power_window.assign(power_window, 0.0);
		beta_power_window.assign(power_window, 0.0);
		power_window_index = 0;
		power_window_count = 0;
		theta_power_sum = 0.0;
		beta_power_sum = 0.0;

		// 1 masodperces RMS ablak a forras sajat mintaveteleval.
		alpha_rms_window = std::max(1, (int)std::round(sampling_rate));
		alpha_rms_history.assign(alpha_rms_window, 0.0f);
		alpha_rms_sumsq = 0.0;
		alpha_rms_index = 0;
		alpha_rms_count = 0;

		active_channels.fill(false);
		for (int ch = 0; ch < profile.active_count && ch < 8; ++ch)
			active_channels[ch] = true;

		SetupPreprocess(sampling_rate, mode);

		if (mode == SignalMode::EMG)
			SetupEmg(sampling_rate);
	}

	void SetupPreprocess(double sampling_rate, SignalMode mode)
	{
		// EMG-ben nincs ertelme 1 Hz-rol indulni: az izomjel savja 20 Hz folott
		// kezdodik, lentebb csak mozgasi mutermek van.
		const double cutoff = (mode == SignalMode::EMG) ? f_pre_highpass_emg : f_pre_highpass;
		for (int ch = 0; ch < 8; ch++)
			pre_highpass_filters[ch].setup(sampling_rate, cutoff);

		const double nyquist = sampling_rate * 0.5;
		pre_notch_count = 0;
		for (int k = 1; k <= PRE_MAX_NOTCH; ++k)
		{
			const double frequency = 50.0 * k;
			if (frequency >= nyquist * 0.95)
				break;

			for (int ch = 0; ch < 8; ch++)
				pre_notch_filters[pre_notch_count][ch].setup(sampling_rate, frequency, f_pre_notch_width);

			pre_notch_count++;
		}

		dc_offset.fill(0.0f);
		dc_initialized = false;
	}

	void SetupEmg(double sampling_rate)
	{
		const double nyquist = sampling_rate * 0.5;

		// A savot a Nyquist ala huzzuk, kulonben az Iir ervenytelen egyutthatokat
		// szamolna. MindRove-nal (500 Hz) ez a teljes 20-240 Hz-et meghagyja.
		const double high = std::min(f_emg_high, nyquist * 0.9);
		const double low = std::min(f_emg_low, high * 0.5);
		const double center = (low + high) * 0.5;
		const double width = high - low;

		for (int ch = 0; ch < 8; ch++)
			emg_band_filters[ch].setup(sampling_rate, center, width);

		// Halozati zaj es felharmonikusai, ameddig a Nyquist engedi.
		emg_notch_count = 0;
		for (int k = 1; k <= EMG_MAX_NOTCH; ++k)
		{
			const double frequency = 50.0 * k;
			if (frequency >= nyquist * 0.95)
				break;

			for (int ch = 0; ch < 8; ch++)
				emg_notch_filters[emg_notch_count][ch].setup(sampling_rate, frequency, f_emg_notch_width);

			emg_notch_count++;
		}

		emg_rms_window = std::max(1, (int)(EMG_RMS_SEC * (float)sampling_rate));
		for (int ch = 0; ch < 8; ch++)
			emg_rms_history[ch].assign(emg_rms_window, 0.0f);

		emg_rms_sumsq.fill(0.0);
		emg_rms_index = 0;
		emg_rms_count = 0;

		std::cout << "EMG mode: band " << low << "-" << high << " Hz, "
			<< emg_notch_count << " notch, RMS window " << emg_rms_window
			<< " samples" << std::endl;
	}
};

// ---------------------------------------------------------------------------
// Valos ideju utemezes a rogzitett (CSV) es a szintetikus (TEST) forrashoz.
//
// Korabban mintankent fix 4 ms-ot aludtunk. A Windows idozito-granularitasa
// alapertelmezetten ~15,6 ms, ezert ebbol 250 Hz helyett ~64 minta/sec lett,
// es a hiba mintankent halmozodott. Itt abszolut hataridohoz igazitunk: a
// k-adik minta a start + k/FS idopontban esedekes. Ha lemaradtunk, a
// sleep_until azonnal visszater es a kovetkezo mintak "utolernek", igy az
// atlagos utem pontosan FS marad. A TimerResolutionGuard 1 ms-ra allitja a
// granularitast, hogy az utolerés ne nagy csomagokban tortenjen.
// ---------------------------------------------------------------------------
class TimerResolutionGuard
{
public:
	TimerResolutionGuard() : active_(timeBeginPeriod(1) == TIMERR_NOERROR) {}
	~TimerResolutionGuard() { if (active_) timeEndPeriod(1); }

	TimerResolutionGuard(const TimerResolutionGuard&) = delete;
	TimerResolutionGuard& operator=(const TimerResolutionGuard&) = delete;

private:
	bool active_;
};

class SamplePacer
{
public:
	explicit SamplePacer(double sampling_rate)
		: period_(sampling_rate > 0.0 ? 1.0 / sampling_rate : 0.0),
		start_(std::chrono::steady_clock::now()),
		emitted_(0)
	{
	}

	// Egy kibocsatott minta utan hivando.
	void WaitForNext()
	{
		if (period_ <= 0.0)
			return;

		++emitted_;
		std::this_thread::sleep_until(DueTime());
	}

	// Szunet utan hivando: a kezdopontot ugy tolja el, hogy az eddig kibocsatott
	// mintak epp most legyenek esedekesek. Enelkul a szunet ideje lemaradaskent
	// jelenne meg, es a folytatas gyorsitva "utolerne".
	void Rebase()
	{
		if (period_ <= 0.0)
			return;

		start_ += std::chrono::steady_clock::now() - DueTime();
	}

private:
	std::chrono::steady_clock::time_point DueTime() const
	{
		return start_ + std::chrono::duration_cast<std::chrono::steady_clock::duration>(
			std::chrono::duration<double>(period_ * (double)emitted_));
	}

	double period_;
	std::chrono::steady_clock::time_point start_;
	long long emitted_;
};

// Szunet eseten itt varakozik az akvizicios szal. Igazzal ter vissza, ha
// tenylegesen volt szunet - ilyenkor a hivonak ujra kell alapoznia az utemezot.
static bool WaitWhilePaused()
{
	if (!g_acq_paused.load())
		return false;

	while (g_acq_paused.load() && g_acq_running.load())
		std::this_thread::sleep_for(std::chrono::milliseconds(20));

	return true;
}

// Minden munkamenet indulasakor lefut, igy az ujraindulas tisztan az elejerol
// kezd: nem maradnak benne az elozo menet gorbei, csucsjelolesei es kurzora.
static void InitializeAcquisitionBuffers()
{
	{
		std::lock_guard<std::mutex> disp_lock(g_disp_iteration.mtx);
		g_disp_iteration.integer = 0;
	}
	{
		std::lock_guard<std::mutex> int_lock(g_int.mtx);
		g_int.integer = 0;
	}
	{
		std::lock_guard<std::mutex> points_lock(g_points.mtx);
		g_points.points.clear();
	}
	InitializeSharedData(g_data_raw);
	InitializeSharedData(g_data);
	InitializeSharedData(g_data_delta);
	InitializeSharedData(g_data_theta);
	InitializeSharedData(g_data_beta);
	InitializeSharedData(g_data_gamma);
	InitializeSharedData(g_data_pre);
	InitializeSharedData(g_data_emg_filtered);
	InitializeSharedData(g_data_emg_rms);
	InitializeSharedVector(g_theta_beta_ratio);
	InitializeSharedVector(g_alpha_rms);
}

// ---------------------------------------------------------------------------
// Eloszures: DC-elolevonas -> 1 Hz felulatereszto -> 50/100 Hz notch -> CAR.
//
// Minden forrasra (Unicorn, MindRove, CSV, Test) es a Review-ra is ugyanez fut.
// A szurok akkor is futnak, ha a kapcsolo ki van kapcsolva: csak az dol el,
// hogy a kimenetuket vagy a bemenetuket adjuk tovabb. Igy a szuro allapota
// mindig friss, es a kapcsolgatas nem okoz beallasi tranzienst.
// ---------------------------------------------------------------------------
static std::array<float, 8> Preprocess(const std::array<float, 8>& raw, AcquisitionState& state)
{
	// A munkamenet elso mintaja a referencia-DC. Enelkul a tobb tizezer uV-os
	// eltolas miatt az 1 Hz-es felulatereszto masodpercekig allna be.
	if (!state.dc_initialized)
	{
		for (int ch = 0; ch < 8; ++ch)
			state.dc_offset[ch] = raw[ch];

		state.dc_initialized = true;
	}

	const bool use_highpass = g_pre_highpass.load(std::memory_order_relaxed);
	const bool use_notch = g_pre_notch.load(std::memory_order_relaxed);
	const bool use_car = g_pre_car.load(std::memory_order_relaxed);

	std::array<float, 8> out{};

	for (int ch = 0; ch < 8; ++ch)
	{
		const float dc_removed = raw[ch] - state.dc_offset[ch];

		const float highpassed = state.pre_highpass_filters[ch].filter(dc_removed);
		float value = use_highpass ? highpassed : dc_removed;

		for (int n = 0; n < state.pre_notch_count; ++n)
		{
			const float notched = state.pre_notch_filters[n][ch].filter(value);
			if (use_notch)
				value = notched;
		}

		out[ch] = value;
	}

	// CAR: a kozos modusu (referencia/fulcsipesz eredetu) komponens levonasa.
	// Csak a tenylegesen hasznalt csatornak atlagolodnak.
	if (use_car)
	{
		double sum = 0.0;
		int count = 0;
		for (int ch = 0; ch < 8; ++ch)
		{
			if (!state.active_channels[ch])
				continue;

			sum += out[ch];
			count++;
		}

		if (count > 0)
		{
			const float average = (float)(sum / count);
			for (int ch = 0; ch < 8; ++ch)
			{
				if (state.active_channels[ch])
					out[ch] -= average;
			}
		}
	}

	return out;
}

// A korpuffer-index leptetese. Mindket feldolgozasi mod ezt hasznalja: enelkul
// nem mozdul a write-kurzor es nem valt ablakot a megjelenites. Igazzal ter
// vissza, ha epp korbefordultunk - az EEG ag ilyenkor inditja az FFT-t, az EMG
// ag csak az ablakszamlalot lepteti.
static bool AdvanceRingIndex(AcquisitionState& state)
{
	if (state.iteration == fft_sample_size - 1)
	{
		if (!state.init_flag)
			state.init_flag = true;

		state.iteration = 0;
		return true;
	}

	state.iteration++;
	return false;
}

// EEG profil: alfa/theta/beta szures, occipitalis atlag, csucsdetektalas es
// ablakonkenti FFT. A logika valtozatlan, csak kulon fuggvenybe emelve.
static void ProcessEegSample(const std::array<float, 8>& sample, AcquisitionState& state,
	int iteration, bool async_frequency_update)
{
	std::array<float, 8> filtered_sample{};
	std::array<float, 8> delta_sample{};
	std::array<float, 8> theta_sample{};
	std::array<float, 8> beta_sample{};
	std::array<float, 8> gamma_sample{};
	for (int i = 0; i < 8; ++i)
	{
		filtered_sample[i] = state.alpha_filters[i].filter(sample[i]);
		delta_sample[i] = state.delta_filters[i].filter(sample[i]);
		theta_sample[i] = state.theta_filters[i].filter(sample[i]);
		beta_sample[i] = state.beta_filters[i].filter(sample[i]);
		gamma_sample[i] = state.gamma_filters[i].filter(sample[i]);
	}

	{
		std::lock_guard<std::mutex> filt_lock(g_data.mtx);
		for (int i = 0; i < 8; ++i)
			g_data.data[i][iteration] = filtered_sample[i];
	}
	{
		std::lock_guard<std::mutex> delta_lock(g_data_delta.mtx);
		for (int i = 0; i < 8; ++i)
			g_data_delta.data[i][iteration] = delta_sample[i];
	}
	{
		std::lock_guard<std::mutex> theta_lock(g_data_theta.mtx);
		for (int i = 0; i < 8; ++i)
			g_data_theta.data[i][iteration] = theta_sample[i];
	}
	{
		std::lock_guard<std::mutex> beta_lock(g_data_beta.mtx);
		for (int i = 0; i < 8; ++i)
			g_data_beta.data[i][iteration] = beta_sample[i];
	}
	{
		std::lock_guard<std::mutex> gamma_lock(g_data_gamma.mtx);
		for (int i = 0; i < 8; ++i)
			g_data_gamma.data[i][iteration] = gamma_sample[i];
	}

	UpdateThetaBetaRatio(state.profile.ratio_channels, theta_sample, beta_sample, iteration, state.theta_power_window, state.beta_power_window,
		state.power_window_index, state.power_window_count, state.theta_power_sum, state.beta_power_sum);

	// Csak az aktiv csatornakat atlagoljuk: arc-nal a ket nem letezo csatorna
	// nullaval huzna le az atlagot.
	const int active = std::max(1, std::min(state.profile.active_count, 8));

	state.theta_trace[iteration] = 0.0f;
	state.beta_trace[iteration] = 0.0f;
	for (int i = 0; i < active; ++i)
	{
		state.theta_trace[iteration] += theta_sample[i];
		state.beta_trace[iteration] += beta_sample[i];
	}
	state.theta_trace[iteration] /= (float)active;
	state.beta_trace[iteration] /= (float)active;

	// Unicornnal az occipitalis CH6-8 atlaga, arc-nal a kozponti mu-csatornake.
	double alpha_sum = 0.0;
	for (int ch : state.profile.alpha_channels)
	{
		if (ch >= 0 && ch < 8)
			alpha_sum += filtered_sample[ch];
	}

	const size_t alpha_count = state.profile.alpha_channels.empty() ? 1 : state.profile.alpha_channels.size();
	const float alpha_mean = (float)(alpha_sum / alpha_count);
	state.posterior_trace[iteration] = alpha_mean;

	// Az alfa/mu RMS-t itt, mintankent szamoljuk - ugyanugy, mint a theta/beta
	// aranyt. Korabban a GUI szamolta ujra kepkockankent az EGESZ korpufferre,
	// linearis tombkent kezelve: a csuszoablak igy atlogott a korpuffer
	// varratan, es a write-kurzor korul a legfrissebb mintakat keverte az egy
	// ablakkal regebbiekkel. Ettol torzult a gorbe a piros vonal kornyeken.
	{
		const float oldest = state.alpha_rms_history[state.alpha_rms_index];
		state.alpha_rms_sumsq -= (double)oldest * (double)oldest;
		state.alpha_rms_history[state.alpha_rms_index] = alpha_mean;
		state.alpha_rms_sumsq += (double)alpha_mean * (double)alpha_mean;

		if (state.alpha_rms_sumsq < 0.0)
			state.alpha_rms_sumsq = 0.0;   // lebegopontos maradek levagasa

		const int window_count = (state.alpha_rms_count < state.alpha_rms_window)
			? state.alpha_rms_count + 1
			: state.alpha_rms_window;

		const double rms = std::sqrt(state.alpha_rms_sumsq / (double)window_count);

		state.alpha_rms_index = (state.alpha_rms_index + 1) % state.alpha_rms_window;
		if (state.alpha_rms_count < state.alpha_rms_window)
			state.alpha_rms_count++;

		std::lock_guard<std::mutex> alpha_lock(g_alpha_rms.mtx);
		if (iteration >= 0 && iteration < (int)g_alpha_rms.points.size())
			g_alpha_rms.points[iteration] = rms;
	}

	{
		std::lock_guard<std::mutex> points_lock(g_points.mtx);
		if (!g_points.points.empty() && g_points.points.front() == static_cast<double>(iteration))
			g_points.points.erase(g_points.points.begin());
	}

	if (state.init_flag && !state.peak_detected)
		state.peak_detected = Find_peak(state.posterior_trace, iteration, state.last_peak_idx, state.refractory_samples);

	if (state.peak_detected)
	{
		if (state.phase_counter == -1)
		{
			const double step_time = 1.0 / FS;
			const double angular_frequency_rad = 2.0 * PI * state.alpha_f.load();
			const double angular_frequency = angular_frequency_rad * 180.0 / PI;
			const double phase_per_step = angular_frequency * step_time;

			if (state.phase_shift != 0)
				state.phase_counter = static_cast<int>(std::round(static_cast<double>(state.phase_shift) / phase_per_step));
			else
				state.phase_counter = 0;
		}
		else
		{
			state.phase_counter--;
		}

		if (state.phase_counter == 0)
		{
			std::lock_guard<std::mutex> points_lock(g_points.mtx);
			if (iteration > 1)
				g_points.points.push_back(static_cast<double>(iteration));

			state.peak_detected = false;
			state.phase_counter = -1;
		}
	}

	if (AdvanceRingIndex(state))
	{
		if (!async_frequency_update)
		{
			std::lock_guard<std::mutex> disp_lock(g_disp_iteration.mtx);
			g_disp_iteration.integer++;

			state.alpha_f.store(find_alpha_f(state.posterior_trace, FS, state.profile.alpha_search_low, state.profile.alpha_search_high));
			find_theta_f(state.theta_trace, FS);
			find_beta_f(state.beta_trace, FS);
		}
		else if (!state.alpha_thread_running.load())
		{
			{
				std::lock_guard<std::mutex> disp_lock(g_disp_iteration.mtx);
				g_disp_iteration.integer++;
			}

			state.alpha_thread_running.store(true);
			std::thread([&state,
				posterior_trace = state.posterior_trace,
				theta_trace = state.theta_trace,
				beta_trace = state.beta_trace,
				low = state.profile.alpha_search_low,
				high = state.profile.alpha_search_high]() {
				const double result = find_alpha_f(posterior_trace, FS, low, high);
				state.alpha_f.store(result);
				find_theta_f(theta_trace, FS);
				find_beta_f(beta_trace, FS);
				state.alpha_thread_running.store(false);
				}).detach();
		}
	}
}

// EMG profil (armband): savszures 20-240 Hz, halozati notch-ok, majd
// csatornankenti RMS burkolo ~100 ms-os csuszoablakkal. Az RMS mintankent O(1):
// futo negyzetosszeget vezetunk, es a kieso mintat vonjuk ki.
// Egy EMG minta szurese es RMS-e. Nem ir sem a korpufferbe, sem a review
// tomboibe, igy az elo ag es a felvetel-betoltes ugyanazt a szamitast hasznalja.
static void ComputeEmgSample(const std::array<float, 8>& sample, AcquisitionState& state,
	std::array<float, 8>& out_filtered, std::array<float, 8>& out_rms)
{
	for (int ch = 0; ch < 8; ++ch)
	{
		float value = state.emg_band_filters[ch].filter(sample[ch]);
		for (int n = 0; n < state.emg_notch_count; ++n)
			value = state.emg_notch_filters[n][ch].filter(value);

		out_filtered[ch] = value;

		// Csuszoablakos RMS: a legregebbi negyzet kivonasa, az ujnak hozzaadasa.
		const float oldest = state.emg_rms_history[ch][state.emg_rms_index];
		state.emg_rms_sumsq[ch] -= (double)oldest * (double)oldest;
		state.emg_rms_history[ch][state.emg_rms_index] = value;
		state.emg_rms_sumsq[ch] += (double)value * (double)value;

		if (state.emg_rms_sumsq[ch] < 0.0)
			state.emg_rms_sumsq[ch] = 0.0;   // lebegopontos maradek levagasa

		const int count = (state.emg_rms_count < state.emg_rms_window)
			? state.emg_rms_count + 1
			: state.emg_rms_window;

		out_rms[ch] = (float)std::sqrt(state.emg_rms_sumsq[ch] / (double)count);
	}

	state.emg_rms_index = (state.emg_rms_index + 1) % state.emg_rms_window;
	if (state.emg_rms_count < state.emg_rms_window)
		state.emg_rms_count++;
}

static void ProcessEmgSample(const std::array<float, 8>& sample, AcquisitionState& state, int iteration)
{
	std::array<float, 8> filtered{};
	std::array<float, 8> rms{};
	ComputeEmgSample(sample, state, filtered, rms);

	{
		std::lock_guard<std::mutex> lock(g_data_emg_filtered.mtx);
		for (int ch = 0; ch < 8; ++ch)
			g_data_emg_filtered.data[ch][iteration] = filtered[ch];
	}
	{
		std::lock_guard<std::mutex> lock(g_data_emg_rms.mtx);
		for (int ch = 0; ch < 8; ++ch)
			g_data_emg_rms.data[ch][iteration] = rms[ch];
	}

	if (AdvanceRingIndex(state))
	{
		std::lock_guard<std::mutex> disp_lock(g_disp_iteration.mtx);
		g_disp_iteration.integer++;
	}
}

// Kozos belepesi pont: rogzites, nyers puffer, majd a mod szerinti feldolgozas.
static void ProcessSample(const std::array<float, 8>& sample, AcquisitionState& state, bool async_frequency_update)
{
	RecordSample(sample);   // nyers minta rogzitese, meg a feldolgozas elott

	const int iteration = state.iteration;

	{
		std::lock_guard<std::mutex> raw_lock(g_data_raw.mtx);
		for (int i = 0; i < 8; ++i)
			g_data_raw.data[i][iteration] = sample[i];
	}

	// Innentol minden elemzes az eloszurt jelen dolgozik.
	const std::array<float, 8> pre = Preprocess(sample, state);

	{
		std::lock_guard<std::mutex> pre_lock(g_data_pre.mtx);
		for (int i = 0; i < 8; ++i)
			g_data_pre.data[i][iteration] = pre[i];
	}

	if (g_signal_mode.load() == SignalMode::EMG)
		ProcessEmgSample(pre, state, iteration);
	else
		ProcessEegSample(pre, state, iteration, async_frequency_update);

	{
		std::lock_guard<std::mutex> int_lock(g_int.mtx);
		g_int.integer = state.iteration % fft_sample_size;
	}
}

// ---------------------------------------------------------------------------
// Review: a felvetel betoltese es egyszeri feldolgozasa.
// ---------------------------------------------------------------------------

// A "# fs=..." sort a rogzites irja a fajl elejere. Ha nincs (regebbi vagy
// idegen felvetel), marad az alapertelmezett 250 Hz.
static float ParseSamplingRateHeader(const std::string& line, float fallback)
{
	static const std::string prefix = "# fs=";
	if (line.size() <= prefix.size() || line.compare(0, prefix.size(), prefix) != 0)
		return fallback;

	try
	{
		const float value = std::stof(line.substr(prefix.size()));
		return (value > 0.0f) ? value : fallback;
	}
	catch (const std::exception&)
	{
		return fallback;
	}
}

// A "# device=..." sort a rogzites irja a fajl elejere.
static bool ParseDeviceHeader(const std::string& line, std::string& out_device)
{
	static const std::string prefix = "# device=";
	if (line.size() <= prefix.size() || line.compare(0, prefix.size(), prefix) != 0)
		return false;

	std::string value = line.substr(prefix.size());

	// Sorvegi szemet (CR, szokoz) levagasa.
	while (!value.empty() && std::isspace((unsigned char)value.back()))
		value.pop_back();

	if (value.empty())
		return false;

	out_device = value;
	return true;
}

// A "# channels=N" sort a rogzites irja; ebbol derul ki, hany valodi csatorna
// van a 8 oszlopban (arc: 6). Hianya eseten 8-at feltetelezunk.
static bool ParseChannelCountHeader(const std::string& line, int& out_count)
{
	static const std::string prefix = "# channels=";
	if (line.size() <= prefix.size() || line.compare(0, prefix.size(), prefix) != 0)
		return false;

	try
	{
		const int value = std::stoi(line.substr(prefix.size()));
		if (value < 1 || value > 8)
			return false;

		out_count = value;
		return true;
	}
	catch (const std::exception&)
	{
		return false;
	}
}

struct RecordingHeader
{
	float sampling_rate = 250.0f;
	std::string device;                   // ures: ismeretlen (regi felvetel)
	SignalMode mode = SignalMode::EEG;
	int channel_count = 8;
};

// A fajl elejen allo "#" sorokbol olvassa ki a mintavetelt es az eszkozt, majd
// visszatekeri a streamet, hogy a hivo elolrol dolgozhassa fel a fajlt.
// Fejlec nelkuli (regi vagy idegen) fajlnal marad a 250 Hz es az EEG mod.
static RecordingHeader ReadRecordingHeader(std::istream& stream)
{
	RecordingHeader header;

	const std::streampos start = stream.tellg();

	std::string line;
	int inspected = 0;
	while (inspected < 8 && std::getline(stream, line))
	{
		if (line.empty() || line[0] != '#')
			break;

		header.sampling_rate = ParseSamplingRateHeader(line, header.sampling_rate);
		ParseDeviceHeader(line, header.device);
		ParseChannelCountHeader(line, header.channel_count);
		inspected++;
	}

	stream.clear();
	stream.seekg(start);

	if (header.device == "armband")
		header.mode = SignalMode::EMG;

	return header;
}

// A felvetelhez tartozo csatornaprofil a fejlecbol. Fejlec nelkul (regi fajl)
// a Unicorn-profil, hogy a meglevo felvetelek pontosan ugy nyiljanak, mint eddig.
static ChannelProfile ProfileFromHeader(const RecordingHeader& header)
{
	ChannelProfile profile = (header.device == "arc")
		? MakeArcProfile()
		: MakeDefaultProfile();

	// A fejlecbeli csatornaszam felulirja a profil alapertelmezeset.
	if (header.channel_count >= 1 && header.channel_count <= 8)
		profile.active_count = header.channel_count;

	return profile;
}

static std::shared_ptr<Recording> LoadRecording(const std::string& path, std::string& error)
{
	std::ifstream file;
	OpenInputFile(file, path);
	if (!file.is_open())
	{
		error = "Error opening recording: " + path;
		return nullptr;
	}

	std::shared_ptr<Recording> rec = std::make_shared<Recording>();
	rec->path = path;

	// Mintavetel es eszkoz a fajl eleji "#" sorokbol; ugyanaz az olvaso, mint a
	// valos ideju lejatszasnal.
	const RecordingHeader header = ReadRecordingHeader(file);
	rec->sampling_rate = header.sampling_rate;
	rec->device = header.device;
	rec->mode = header.mode;
	rec->profile = ProfileFromHeader(header);

	std::string line;
	while (std::getline(file, line))
	{
		std::array<float, 8> sample{};
		if (!TryParseCsvRow(line, sample))
		{
			rec->skipped_rows++;
			continue;
		}

		for (int ch = 0; ch < 8; ++ch)
			rec->raw[ch].push_back(sample[ch]);
	}

	const size_t n = rec->raw[0].size();
	if (n < 3)
	{
		error = "No usable data rows in: " + path;
		return nullptr;
	}

	// A szures a nyers (DC-t is tartalmazo) jelbol indul, ezert eloszor abbol
	// szamolunk, es csak utana vonjuk le a csatorna-atlagot a megjelenitendo
	// nyers gorbebol - ugyanugy, ahogy az elo Raw nezet teszi.
	// Ugyanazok a szurok, mint az elo agon: az AcquisitionState allitja be oket,
	// igy a szuroparameterek egy helyen maradnak.
	AcquisitionState state((double)rec->sampling_rate, 0, rec->mode, rec->profile);

	// Ugyanaz az eloszures fut, mint az elo agon, es a betolteskori
	// kapcsoloallast elmentjuk, hogy a Review fejlecben kiirhassuk.
	rec->pre_highpass = g_pre_highpass.load();
	rec->pre_notch = g_pre_notch.load();
	rec->pre_car = g_pre_car.load();

	for (int ch = 0; ch < 8; ++ch)
		rec->filtered[ch].resize(n);

	{
		std::array<float, 8> sample{};
		for (size_t i = 0; i < n; ++i)
		{
			for (int ch = 0; ch < 8; ++ch)
				sample[ch] = rec->raw[ch][i];

			const std::array<float, 8> pre = Preprocess(sample, state);
			for (int ch = 0; ch < 8; ++ch)
				rec->filtered[ch][i] = pre[ch];
		}
	}

	// Armband-felvetel: EMG-profil, az alfa/theta/beta elemzesnek izomjelen
	// nincs ertelme. Ugyanaz a ComputeEmgSample fut, mint az elo agon.
	if (rec->mode == SignalMode::EMG)
	{
		for (int ch = 0; ch < 8; ++ch)
		{
			rec->emg_filtered[ch].resize(n);
			rec->emg_rms[ch].resize(n);
		}

		std::array<float, 8> sample{};
		std::array<float, 8> filtered{};
		std::array<float, 8> rms{};

		for (size_t i = 0; i < n; ++i)
		{
			for (int ch = 0; ch < 8; ++ch)
				sample[ch] = rec->filtered[ch][i];

			ComputeEmgSample(sample, state, filtered, rms);

			for (int ch = 0; ch < 8; ++ch)
			{
				rec->emg_filtered[ch][i] = filtered[ch];
				rec->emg_rms[ch][i] = rms[ch];
			}
		}

		RemoveChannelMean(rec->raw);
		return rec;
	}

	for (int ch = 0; ch < 8; ++ch)
	{
		rec->delta[ch].resize(n);
		rec->alpha[ch].resize(n);
		rec->theta[ch].resize(n);
		rec->beta[ch].resize(n);
		rec->gamma[ch].resize(n);
	}
	rec->ratio.resize(n);

	// 1 s-os ablak a felvetel sajat mintavetelebol (mint az elo agon).
	const int power_window = std::max(1, (int)std::round(rec->sampling_rate));
	std::vector<double> theta_window(power_window, 0.0);
	std::vector<double> beta_window(power_window, 0.0);
	int window_index = 0;
	int window_count = 0;
	double theta_sum = 0.0;
	double beta_sum = 0.0;

	std::vector<float> posterior(n, 0.0f);

	for (size_t i = 0; i < n; ++i)
	{
		std::array<float, 8> alpha_sample{};
		std::array<float, 8> theta_sample{};
		std::array<float, 8> beta_sample{};

		for (int ch = 0; ch < 8; ++ch)
		{
			// A savszurok az eloszurt jelet kapjak, mint az elo agon.
			const float pre_value = rec->filtered[ch][i];
			alpha_sample[ch] = state.alpha_filters[ch].filter(pre_value);
			theta_sample[ch] = state.theta_filters[ch].filter(pre_value);
			beta_sample[ch] = state.beta_filters[ch].filter(pre_value);

			rec->delta[ch][i] = state.delta_filters[ch].filter(pre_value);
			rec->gamma[ch][i] = state.gamma_filters[ch].filter(pre_value);
			rec->alpha[ch][i] = alpha_sample[ch];
			rec->theta[ch][i] = theta_sample[ch];
			rec->beta[ch][i] = beta_sample[ch];
		}

		rec->ratio[i] = ComputeThetaBetaRatio(state.profile.ratio_channels, theta_sample, beta_sample,
			theta_window, beta_window, window_index, window_count, theta_sum, beta_sum);

		posterior[i] = (alpha_sample[5] + alpha_sample[6] + alpha_sample[7]) / 3.0f;
	}

	// Itt a felvetel sajat mintavetele szerint 1 masodperc az RMS ablak.
	ComputeAlphaGroupRms(rec->alpha, state.profile.alpha_channels, (int)rec->sampling_rate, rec->occipital_rms);

	// A megjelenitendo nyers gorbebol levonjuk a csatorna-atlagot; enelkul a
	// tobb tizezer uV-os DC eltolas mellett a jel nem latszana.
	RemoveChannelMean(rec->raw);

	// Alpha csucsok. Az elso ket mintat kihagyjuk: a Find_peak korbeforduló
	// indexkezelese a korpufferre valo, itt a tomb linearis.
	int last_peak_idx = -1000;
	const int review_refractory = std::max(1, (int)std::round(0.048 * (double)rec->sampling_rate));
	for (size_t i = 2; i < n; ++i)
	{
		// A refrakter ido a FELVETEL sajat mintavetelebol, nem a globalis FS-bol.
		if (Find_peak(posterior, (unsigned int)i, last_peak_idx, review_refractory))
			rec->alpha_peak_times.push_back((double)i / (double)rec->sampling_rate);
	}

	return rec;
}

static std::thread g_review_thread;

static void StopReview()
{
	if (g_review_thread.joinable())
		g_review_thread.join();

	std::lock_guard<std::mutex> lock(g_review_mtx);
	g_review.reset();
	g_review_error.clear();
}

static void StartReview(const std::string& path)
{
	if (g_review_thread.joinable())
		g_review_thread.join();

	{
		std::lock_guard<std::mutex> lock(g_review_mtx);
		g_review.reset();
		g_review_error.clear();
	}

	g_review_loading.store(true);
	g_review_thread = std::thread([path]() {
		std::string error;
		std::shared_ptr<Recording> rec = LoadRecording(path, error);

		if (rec)
		{
			std::cout << "Review loaded: " << path << " ("
				<< rec->SampleCount() << " samples, "
				<< rec->DurationSec() << " s @ " << rec->sampling_rate << " Hz, "
				<< rec->alpha_peak_times.size() << " alpha peaks)" << std::endl;
		}
		else
		{
			std::cerr << error << "\n";
		}

		{
			std::lock_guard<std::mutex> lock(g_review_mtx);
			g_review = rec;
			g_review_error = error;
		}
		g_review_loading.store(false);
		});
}

static bool IsEscPressed()
{
	if (!_kbhit())
		return false;

	const int key = _getch();
	if (key == 27)
	{
		std::cout << "ESC pressed. Stopping acquisition.\n";
		g_acq_running.store(false);   // csak a munkamenetet allitja le, a programot nem
		return true;
	}

	return false;
}

static void RunMindRoveAcquisition()
{
	std::cout << "MindRove Acquisition" << std::endl;
	std::cout << "--------------------" << std::endl << std::endl;

	MindRoveInputParams params;
	if (MINDROVE_IP_ADDRESS[0] != '\0')
		params.ip_address = MINDROVE_IP_ADDRESS;
	if (MINDROVE_IP_PORT > 0)
		params.ip_port = MINDROVE_IP_PORT;

	BoardShim board(MINDROVE_BOARD_ID, params);
	bool session_prepared = false;
	bool stream_started = false;

	try
	{
		const int sampling_rate = BoardShim::get_sampling_rate(MINDROVE_BOARD_ID);
		SetSamplingRate((float)sampling_rate);   // FS/DT/WINDOW_SEC atvezetese (MindRove jellemzoen 500 Hz)
		std::cout << "Sampling Rate: " << sampling_rate << " Hz" << std::endl;

		// A board descriptor az arc-ra es az armbandre ugyanaz (kozos board ID),
		// ezert a csatornalistat is ugyanugy kapjuk. Kiirjuk, amit az eszkoz
		// tenylegesen jelent, mert ez az egyetlen tampont a kiosztashoz.
		const std::vector<int> eeg_channels = BoardShim::get_eeg_channels(MINDROVE_BOARD_ID);
		const std::vector<int> emg_channels = BoardShim::get_emg_channels(MINDROVE_BOARD_ID);
		std::cout << "MindRove device: " << MindRoveDeviceName(CurrentMindRoveDevice())
			<< ", eeg channels: " << eeg_channels.size()
			<< ", emg channels: " << emg_channels.size() << std::endl;

		// A konkret SDK-indexek kiirasa: ez az egyetlen tampont ahhoz, hogy az
		// arc kiosztasa ellenorizheto legyen.
		std::cout << "  eeg channel indices:";
		for (int index : eeg_channels)
			std::cout << " " << index;
		std::cout << std::endl;
		std::cout << "  emg channel indices:";
		for (int index : emg_channels)
			std::cout << " " << index;
		std::cout << std::endl;

		if (eeg_channels.empty())
		{
			SetAcquisitionError("MindRove board returned no data channels.");
			return;
		}

		// Az arc 6 valodi csatornat ad; a profil ezt tudja. A hianyzo helyeket
		// nullaval toltjuk, hogy a fix 8-as tomb-meret maradjon.
		const int profile_channels = CurrentProfile()->active_count;
		const int usable_channels = std::min({ (int)eeg_channels.size(), profile_channels, 8 });
		if (usable_channels < 8)
		{
			std::cout << "Using " << usable_channels
				<< " channels; the rest will be zero-filled." << std::endl;
		}

		AcquisitionState state(FS, 0, g_signal_mode.load(), *CurrentProfile());

		// A nem jelentett csatornak nullaval toltodnek; a CAR atlagabol ki kell
		// hagyni oket, kulonben lehuzzak az atlagot.
		for (int ch = usable_channels; ch < 8; ++ch)
			state.active_channels[ch] = false;

		board.prepare_session();
		session_prepared = true;
		board.start_stream();
		stream_started = true;

		std::cout << "MindRove stream started." << std::endl;

		while (g_acq_running)
		{
			if (IsEscPressed())
				break;

			const int available_samples = board.get_board_data_count();
			if (available_samples <= 0)
			{
				std::this_thread::sleep_for(std::chrono::milliseconds(2));
				continue;
			}

			const int samples_to_read = std::min(available_samples, 32);
			MindRoveArray<double, 2> data = board.get_board_data(samples_to_read, (int)MindRovePresets::DEFAULT_PRESET);
			const int sample_count = data.get_size(1);

			for (int sample_index = 0; sample_index < sample_count && g_acq_running; ++sample_index)
			{
				std::array<float, 8> sample{};   // a nem jelentett csatornak nullak maradnak
				for (int ch = 0; ch < usable_channels; ++ch)
					sample[ch] = static_cast<float>(data(eeg_channels[ch], sample_index));

				ProcessSample(sample, state, false);
			}
		}

		if (stream_started)
			board.stop_stream();
		if (session_prepared)
			board.release_session();

		std::cout << "MindRove stream stopped." << std::endl;
	}
	catch (const MindRoveException& ex)
	{
		if (stream_started)
			board.stop_stream();
		if (session_prepared)
			board.release_session();
		SetAcquisitionError(std::string("MindRove error: ") + ex.what());
	}
	catch (const std::exception& ex)
	{
		if (stream_started)
			board.stop_stream();
		if (session_prepared)
			board.release_session();
		SetAcquisitionError(std::string("MindRove std::exception: ") + ex.what());
	}
}

static void RunCsvAcquisition()
{
	const std::string csv_path = CurrentCsvPath();

	std::ifstream file;
	OpenInputFile(file, csv_path);
	if (!file.is_open())
	{
		SetAcquisitionError("Error opening CSV file: " + csv_path);
		return;
	}

	// A mintavetelt es az eszkozt a fajl eleji "#" sorok adjak meg, ha vannak;
	// enelkul (regebbi vagy idegen felvetel) marad a 250 Hz es az EEG mod.
	// Armband-felvetelt EMG-modban kell visszajatszani, kulonben az alfa/theta/
	// beta elemzes futna ra, aminek izomjelen nincs ertelme.
	const RecordingHeader header = ReadRecordingHeader(file);
	SetSamplingRate(header.sampling_rate);
	g_signal_mode.store(header.mode);
	SetCurrentProfile(ProfileFromHeader(header));

	std::cout << "Reading CSV file: " << csv_path << " @ " << header.sampling_rate << " Hz, device: "
		<< (header.device.empty() ? "unknown" : header.device)
		<< (header.mode == SignalMode::EMG ? " (EMG mode)" : "") << std::endl;

	AcquisitionState state(FS, 0, g_signal_mode.load(), *CurrentProfile());
	SamplePacer pacer(FS);
	std::string line;
	size_t csv_rows_read = 0;
	size_t csv_rows_skipped = 0;
	bool first_csv_row = true;

	while (g_acq_running)
	{
		if (WaitWhilePaused())
			pacer.Rebase();

		if (!g_acq_running || !std::getline(file, line))
			break;

		std::array<float, 8> sample{};
		if (!TryParseCsvRow(line, sample))
		{
			if (first_csv_row)
				std::cout << "First CSV row ignored because it does not contain 8 numeric values." << std::endl;

			csv_rows_skipped++;
			first_csv_row = false;
			continue;
		}
		first_csv_row = false;
		csv_rows_read++;

		ProcessSample(sample, state, false);

		pacer.WaitForNext();
	}

	std::cout << "CSV finished. Rows read: " << csv_rows_read
		<< ", skipped: " << csv_rows_skipped << std::endl;
	// Nem allitjuk le a programot: a munkamenet veget a Data_aquisition() jelzi
	// a g_acq_running torlesevel, a mar beolvasott adat a GUI-ban marad.
}

static void RunTestAcquisition()
{
	// Szintetikus jel: 250 Hz, 40 sec-es szemnyitas/szemcsukas ciklussal.
	SetSamplingRate(250.0f);

	AcquisitionState state(FS, 0, g_signal_mode.load(), *CurrentProfile());
	SamplePacer pacer(FS);
	float t = 0.0f;

	while (g_acq_running)
	{
		if (WaitWhilePaused())
			pacer.Rebase();

		if (!g_acq_running)
			break;

		std::array<float, 8> sample{};

		const float block_time = std::fmod(t, 40.0f);
		const bool eyes_closed = (block_time < 10.0f) || (block_time >= 20.0f && block_time < 30.0f);

		for (int ch = 0; ch < 8; ch++)
		{
			const float base_noise = ((rand() % 1000) / 1000.0f - 0.5f) * 8.0f;
			const float theta = static_cast<float>(6.0f * std::sin(2.0f * PI * 6.0f * t));
			const float beta = static_cast<float>(4.0f * std::sin(2.0f * PI * 20.0f * t));

			const bool posterior = (ch >= 5); // CH6-CH8

			float alpha_amp = 0.0f;
			if (posterior)
				alpha_amp = eyes_closed ? 45.0f : 10.0f;
			else
				alpha_amp = eyes_closed ? 8.0f : 5.0f;

			const float alpha = static_cast<float>(alpha_amp * std::sin(2.0f * PI * 10.0f * t));
			sample[ch] = alpha + theta + beta + base_noise;
		}

		ProcessSample(sample, state, true);

		t += DT;
		pacer.WaitForNext();
	}
}

static void RunUnicornAcquisition()
{
	std::cout << "Unicorn Acquisition Example" << std::endl;
	std::cout << "---------------------------" << std::endl << std::endl;

	// Variable to store error codes.
	int errorCode = UNICORN_ERROR_SUCCESS;

	// Structure that holds the handle for the currecnt session.
	UNICORN_HANDLE deviceHandle = 0;

	try
	{
		// Az eszkozt az Initialization ablakban valasztod ki (Scan gomb), a
		// sorozatszam a munkamenet beallitasaiban erkezik ide. Korabban itt egy
		// std::cin >> deviceId allt: a GUI mar a meresi nezetet mutatta, mikozben
		// a program a konzolablakra vart, ami lefagyasnak latszott.
		const std::string serial = CurrentUnicornSerial();
		if (serial.empty())
		{
			SetAcquisitionError("No Unicorn device selected. Press Scan in the Initialization window.");
			return;
		}

		// Open selected device.
		//-------------------------------------------------------------------------------------
		std::cout << "Trying to connect to '" << serial << "'." << std::endl;
		errorCode = UNICORN_OpenDevice(serial.c_str(), &deviceHandle);

		HandleError(errorCode);
		std::cout << "Connected to '" << serial << "'." << std::endl;
		std::cout << "Device Handle: " << deviceHandle << std::endl;


		float* acquisitionBuffer = NULL;

		// Initialize acquisition members.
		//-------------------------------------------------------------------------------------
		unsigned int numberOfChannelsToAcquire = 0;
		errorCode = UNICORN_GetNumberOfAcquiredChannels(deviceHandle, &numberOfChannelsToAcquire);
		HandleError(errorCode);

		UNICORN_AMPLIFIER_CONFIGURATION configuration;
		errorCode = UNICORN_GetConfiguration(deviceHandle, &configuration);
		HandleError(errorCode);

		int samplingRate = UNICORN_SAMPLING_RATE;
		SetSamplingRate((float)samplingRate);   // FS/DT/WINDOW_SEC atvezetese a Unicorn rataja szerint

		// Print acquisition configuration
		std::cout << std::endl;
		std::cout << "Acquisition Configuration:" << std::endl;
		std::cout << "Sampling Rate: " << samplingRate << "Hz" << std::endl;
		std::cout << "Frame Length: " << FRAME_LENGTH << std::endl;
		std::cout << "Number Of Acquired Channels: " << numberOfChannelsToAcquire << std::endl;
		std::cout << "Data Acquisition Length: " << ACQUISITION_DURATION_S << "s" << std::endl;

		//get phase shift
		int phase_shift = 45;

		// Allocate memory for the acquisition buffer.
		int acquisitionBufferLength = numberOfChannelsToAcquire * FRAME_LENGTH;
		acquisitionBuffer = new float[acquisitionBufferLength];

		std::array<uint32_t, 8> eeg_channel_indices{};
		for (int i = 0; i < 8; ++i)
		{
			std::string channel_name = "EEG " + std::to_string(i + 1);
			errorCode = UNICORN_GetChannelIndex(deviceHandle, channel_name.c_str(), &eeg_channel_indices[i]);
			HandleError(errorCode);
		}

		try
		{
			// Start data acquisition.
			//-------------------------------------------------------------------------------------
			errorCode = UNICORN_StartAcquisition(deviceHandle, TESTSIGNAL_ENABLED);
			HandleError(errorCode);
			std::cout << std::endl << "Data acquisition started." << std::endl;

			// Szurok, korpufferek es a peak/FFT allapot egy helyen
			AcquisitionState state((double)samplingRate, phase_shift, SignalMode::EEG, *CurrentProfile());

			// Acquisition loop.
			//-------------------------------------------------------------------------------------
			while (g_acq_running)
			{
				if (IsEscPressed())
					break;

				// 1) Egy frame beolvasása a Unicornból
				errorCode = UNICORN_GetData(
					deviceHandle,
					FRAME_LENGTH,
					acquisitionBuffer,
					acquisitionBufferLength
				);
				HandleError(errorCode);

				// 2) Acquisition buffer -> EEG csatornák (uV)
				std::array<float, 8> channel_buffer{};
				for (int i = 0; i < 8; ++i)
					channel_buffer[i] = acquisitionBuffer[eeg_channel_indices[i]];

				// 3) Szures, korpuffer-frissites, peak-detektalas es FFT: kozos ag
				ProcessSample(channel_buffer, state, false);
			}
			// Stop data acquisition.
				//-------------------------------------------------------------------------------------
			errorCode = UNICORN_StopAcquisition(deviceHandle);
			HandleError(errorCode);
			std::cout << std::endl << "Data acquisition stopped." << std::endl;
		}
		catch (int errorCode)
		{
			// Write error message to console if something goes wrong.
			PrintErrorMessage(errorCode);
		}
		catch (...)
		{
			// Write error message to console if something goes wrong.
			std::cout << std::endl << "An unknown error occurred." << std::endl;
		}

		// Free memory of the acquisition buffer if necessary.
		if (acquisitionBuffer != NULL)
		{
			delete[] acquisitionBuffer;
			acquisitionBuffer = NULL;
		}


		// Close device.
		//-------------------------------------------------------------------------------------
		errorCode = UNICORN_CloseDevice(&deviceHandle);
		HandleError(errorCode);
		std::cout << "Disconnected from Unicorn." << std::endl;
	}
	catch (int errorCode)
	{
		// Write error message to console if something goes wrong.
		PrintErrorMessage(errorCode);
	}
	catch (...)
	{
		// Write error message to console if something goes wrong.
		std::cout << std::endl << "An unknown error occurred." << std::endl;
	}
}

void Data_aquisition()
{
	InitializeAcquisitionBuffers();

	const Source source = CurrentSource();

	// A modot es a csatornaprofilt az adataramlas elott kell beallitani,
	// ugyanugy, mint a mintaveteli ratat. A CSV ag ezeket felulirhatja a fajl
	// fejlece alapjan, mielott az elso mintat feldolgozna.
	const MindRoveDevice device = CurrentMindRoveDevice();
	g_signal_mode.store(SignalModeFor(source, device));
	SetCurrentProfile(MakeChannelProfile(source, device));

	switch (source)
	{
	case Source::MINDROVE:
		RunMindRoveAcquisition();   // az FS-t a get_sampling_rate szerint allitja
		break;
	case Source::CSV:
		RunCsvAcquisition();
		break;
	case Source::TEST:
		RunTestAcquisition();
		break;
	case Source::UNICORN:
	default:
		RunUnicornAcquisition();    // az FS-t a UNICORN_SAMPLING_RATE szerint allitja
		break;
	}

	// Barhogy is ert veget (kerésre, hibaval vagy a forras kifogyasaval), innentol
	// nincs futo munkamenet. A GUI ezt latja, es ujat lehet inditani.
	g_acq_running.store(false);
}

// The method throws an exception and forwards the error code if something goes wrong.
//-------------------------------------------------------------------------------------
void HandleError(int errorCode)
{
	if (errorCode != UNICORN_ERROR_SUCCESS)
	{
		throw errorCode;
	}
}

// The method prints an error messag to the console according to the error code.
//-------------------------------------------------------------------------------------
void PrintErrorMessage(int errorCode)
{
	std::cout << std::endl << "An error occurred. Error Code: " << errorCode << " - ";
	std::cout << UNICORN_GetLastErrorText();
	std::cout << std::endl;
}

void GUI11()
{
	MyApp app;
	app.Run();
}

int main(int, char**)
{
	// A GUI-bol jovo utvonalak UTF-8-asak; enelkul az ekezetes nevek a konzolon
	// osszevissza karakterkent jelennek meg.
	SetConsoleOutputCP(CP_UTF8);

	// 1 ms-os idozito-granularitas a program teljes futasara (lasd SamplePacer).
	TimerResolutionGuard timer_resolution;

	// Az akviziciot mar nem itt inditjuk: a forrast az Initialization ablakban
	// lehet valasztani, es a Begin gomb hivja a StartAcquisition()-t.
	GUI11();

	g_app_running.store(false);
	StopAcquisition();
	StopReview();
	StopRecording();

	return 0;
}
