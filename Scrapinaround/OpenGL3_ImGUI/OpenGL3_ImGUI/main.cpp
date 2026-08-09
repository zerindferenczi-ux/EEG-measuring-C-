
#include "App_Class.hpp"
#pragma warning(disable : 4996)
#include <stdio.h>
#include <cstdlib>
#include <conio.h>
#define NOMINMAX
#include <windows.h>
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
#include <chrono>
#include <fstream>
#include <string>
#include <unordered_map>
#include <algorithm>

#include "kiss_fft.h"
#include "Iir.h"

#define DATA_FILE				"data.bin"		// The name of the file which is storing acquired data.
#define ACQUISITION_DURATION_S	10.0f			// The acquisition duration in seconds.
#define FRAME_LENGTH			1				// The number of samples acquired per get data call.
#define TESTSIGNAL_ENABLED		TRUE			// Flag to enable or disable testsignal.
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
const int filter_with = 2;
const double f_theta_center = 5.5;
const double f_theta_width = 3.0;
const double f_beta_center = 21.5;
const double f_beta_width = 17.0;
const int chanel_count = 8;
const double PI = 3.14159265358979323846;


// Include unicorn header-file.
#include "unicorn.h"
#include "board_shim.h"

// Include unicorn lib.
#pragma comment(lib, "Unicorn.lib")

void HandleError(int errorCode);
void PrintErrorMessage(int errorCode);

enum class Source { UNICORN, MINDROVE, CSV, TEST };
const Source g_source = Source::CSV;   // <-- forrasvaltashoz csak ezt az egy sort kell atirni
const char* CSV_FILE_PATH = R"(..\..\Teszt\Peterson\Petedefocus.csv)";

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

struct Sharedbool {
	bool boolean;
	std::mutex mtx;
};


SharedData g_data_raw;
SharedData g_data;
SharedData g_data_theta;
SharedData g_data_beta;
SharedInt g_int;
SharedInt g_disp_iteration;
SharedVector g_points;
SharedVector g_theta_beta_ratio;
Sharedbool g_ssvep_enable;

std::atomic<bool> g_running{ true };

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

static void PlotFilteredSignalWindow(const char* window_title, SharedData& source_data)
{
	std::array<std::vector<float>, 8> local_data;
	int local_index = 0;
	int iteration = 0;

	{
		std::lock_guard<std::mutex> data_lock(source_data.mtx);
		for (int i = 0; i < 8; ++i)
			local_data[i] = source_data.data[i];
	}
	{
		std::lock_guard<std::mutex> int_lock(g_int.mtx);
		local_index = g_int.integer;
	}
	{
		std::lock_guard<std::mutex> disp_lock(g_disp_iteration.mtx);
		iteration = g_disp_iteration.integer;
	}

	ImGui::Begin(window_title);
	const bool display_window_changed = HasDisplayWindowChanged(window_title, iteration);

	for (int ch = 0; ch < 8; ++ch)
	{
		std::string plot_title = "Ch" + std::to_string(ch + 1);

		SetupNextPlotView(display_window_changed);
		if (ImPlot::BeginPlot(plot_title.c_str(), ImVec2(-1, PLOT_HEIGHT), PLOT_FLAGS)) {
			ImPlot::SetupAxes("sec", "microV", PLOT_AXIS_FLAGS, PLOT_AXIS_FLAGS);
			ImPlot::SetNextLineStyle(SIGNAL_LINE_COLOR, SIGNAL_LINE_WEIGHT);
			ImPlot::PlotLine(plot_title.c_str(), local_data[ch].data(), (int)local_data[ch].size(), DT, WINDOW_SEC * iteration, ImPlotItemFlags_NoLegend);

			double xs[] = { ((double)local_index / FS) + (double)iteration * WINDOW_SEC };
			ImPlot::SetNextLineStyle(ImVec4(1, 0, 0, 1), 4.0f);
			ImPlot::PlotInfLines("current space", xs, 1, ImPlotItemFlags_NoLegend, true);

			ImPlot::EndPlot();
		}
	}

	ImGui::End();
}

class MyApp : public App
{
public:
	MyApp() = default;
	~MyApp() = default;

	void StartUp()
	{
	}

	void Update()
	{
		// 1. Show the big demo window (Most of the sample code is in ImGui::ShowDemoWindow()! You can browse its code to learn more about Dear ImGui!).
		if (show_demo_window)
			ImGui::ShowDemoWindow(&show_demo_window);

		const double targetFrameTime = 1.0 / 60.0;

		{
			std::lock_guard<std::mutex> ssvep_lock(g_ssvep_enable.mtx);
			g_ssvep_enable.boolean = (evaluate && ssvep);
		}

		if (evaluate && !show_main_window)
		{
			ImGui::Begin("Navigation");
			ImGui::Checkbox("Show channel data", &show_raw_window);
			ImGui::Checkbox("Show filtered alpha wave", &show_alpha_window);
			ImGui::Checkbox("Show filtered theta wave", &show_theta_window);
			ImGui::Checkbox("Show filtered beta wave", &show_beta_window);
			ImGui::Checkbox("Show Occipital Alpha Avg", &show_occ_alpha_window);
			ImGui::Checkbox("Show Theta/Beta Ratio", &show_theta_beta_ratio_window);
			ImGui::Checkbox("SSVEP measurement", &ssvep);
			ImGui::End();
		}

		if (evaluate && !show_main_window && show_raw_window)			//displaying raw data
		{
			std::array<std::vector<float>, 8> local_data;
			int local_index;
			int iteration;
			std::vector<int> local_points;
			{
				std::lock_guard<std::mutex> lock(g_data_raw.mtx);
				for (int i = 0; i < 8; i++)
				{
					local_data[i] = g_data_raw.data[i];
				}
				std::lock_guard<std::mutex> lock2(g_int.mtx);
				local_index = g_int.integer;
				std::lock_guard<std::mutex> lock3(g_disp_iteration.mtx);
				iteration = g_disp_iteration.integer;
			}
			RemoveChannelMean(local_data);
			// Plot
			ImGui::Begin("EEG measurments");
			const bool display_window_changed = HasDisplayWindowChanged("EEG measurments", iteration);

			for (int i = 0; i < 8; i++)
			{
				std::string plot_title = "Ch" + std::to_string(i+1);
				SetupNextPlotView(display_window_changed);
				if (ImPlot::BeginPlot(plot_title.c_str(), ImVec2(-1, PLOT_HEIGHT), PLOT_FLAGS)) {
					ImPlot::SetupAxes("sec", "microV (DC removed)", PLOT_AXIS_FLAGS, PLOT_AXIS_FLAGS);
					ImPlot::SetNextLineStyle(SIGNAL_LINE_COLOR, SIGNAL_LINE_WEIGHT);
					ImPlot::PlotLine(plot_title.c_str(), local_data[i].data(), (int)local_data[i].size(), DT, WINDOW_SEC * iteration, ImPlotItemFlags_NoLegend);
					double xs[] = { ((double)local_index / 250.0) + (double)iteration * WINDOW_SEC };
					ImPlot::SetNextLineStyle(ImVec4(1, 0, 0, 1), 4.0f);
					ImPlot::PlotInfLines("current space", xs, 1, ImPlotItemFlags_NoLegend, true);
					ImPlot::EndPlot();
				}
			}

			
			ImGui::End();
		}

		if (evaluate && !show_main_window && show_alpha_window)
		{
			std::array<std::vector<float>, 8> local_data;
			int local_index = 0;
			int iteration = 0;
			std::vector<int> local_peak_indices;

			{
				std::lock_guard<std::mutex> data_lock(g_data.mtx);
				for (int i = 0; i < 8; ++i)
					local_data[i] = g_data.data[i];
			}
			{
				std::lock_guard<std::mutex> int_lock(g_int.mtx);
				local_index = g_int.integer;
			}
			{
				std::lock_guard<std::mutex> disp_lock(g_disp_iteration.mtx);
				iteration = g_disp_iteration.integer;
			}
			{
				std::lock_guard<std::mutex> points_lock(g_points.mtx);
				local_peak_indices.reserve(g_points.points.size());
				for (double p : g_points.points)
					local_peak_indices.push_back(static_cast<int>(p));
			}

			std::vector<float> peak_times(local_peak_indices.size());
			for (size_t k = 0; k < local_peak_indices.size(); ++k)
				peak_times[k] = static_cast<float>(local_peak_indices[k] * DT + WINDOW_SEC * iteration);

			ImGui::Begin("Filtered alpha wave (8-12 Hz)");
			const bool display_window_changed = HasDisplayWindowChanged("Filtered alpha wave (8-12 Hz)", iteration);

			for (int ch = 0; ch < 8; ++ch)
			{
				std::string plot_title = "Ch" + std::to_string(ch + 1);

				std::vector<float> point_positions;
				point_positions.reserve(local_peak_indices.size());

				for (int idx : local_peak_indices)
				{
					if (idx >= 0 && idx < (int)local_data[ch].size())
						point_positions.push_back(local_data[ch][idx]);
				}

				SetupNextPlotView(display_window_changed);
				if (ImPlot::BeginPlot(plot_title.c_str(), ImVec2(-1, PLOT_HEIGHT), PLOT_FLAGS)) {
					ImPlot::SetupAxes("sec", "microV", PLOT_AXIS_FLAGS, PLOT_AXIS_FLAGS);
					ImPlot::SetNextLineStyle(SIGNAL_LINE_COLOR, SIGNAL_LINE_WEIGHT);
					ImPlot::PlotLine(plot_title.c_str(),local_data[ch].data(),(int)local_data[ch].size(),DT,WINDOW_SEC * iteration,ImPlotItemFlags_NoLegend);

					double xs[] = { ((double)local_index / FS) + (double)iteration * WINDOW_SEC };
					ImPlot::SetNextLineStyle(ImVec4(1, 0, 0, 1), 4.0f);
					ImPlot::PlotInfLines("current space", xs, 1, ImPlotItemFlags_NoLegend, true);

					if (!peak_times.empty() && peak_times.size() == point_positions.size())
						ImPlot::PlotScatter(
							"detected alpha waves",
							peak_times.data(),
							point_positions.data(),
							(int)point_positions.size()
						);

					ImPlot::EndPlot();
				}
			}

			ImGui::End();
		}

		if (evaluate && !show_main_window && show_theta_window)
		{
			PlotFilteredSignalWindow("Filtered theta wave (4-7 Hz)", g_data_theta);
		}

		if (evaluate && !show_main_window && show_beta_window)
		{
			PlotFilteredSignalWindow("Filtered beta wave (13-30 Hz)", g_data_beta);
		}

		if (evaluate && !show_main_window && show_occ_alpha_window)
		{
			std::array<std::vector<float>, 8> local_data;
			int iteration;
			{
				std::lock_guard<std::mutex> lock(g_data.mtx);
				for (int i = 0; i < 8; i++){
					local_data[i] = g_data.data[i];
				}
				std::lock_guard<std::mutex> lock2(g_disp_iteration.mtx);
				iteration = g_disp_iteration.integer;
			}

			ImGui::Begin("Occipital Alpha Avg (CH6-CH7-CH8)",&show_occ_alpha_window);
			const bool display_window_changed = HasDisplayWindowChanged("Occipital Alpha Avg (CH6-CH7-CH8)", iteration);
			
			static std::vector<float> occ_alpha;
			int size = local_data[5].size();

			if (occ_alpha.size() != size){
				occ_alpha.resize(size);
			}

			for (int i = 0; i < size; i++){
				occ_alpha[i] =
					(local_data[5][i] +
						local_data[6][i] +
						local_data[7][i]) / 3.0f;
			}
			static std::vector<float> occ_alpha_rms;										//RMS of occ_alpha
			occ_alpha_rms.resize(size);

			const int rms_window = 250; // 1 sec @ 250 Hz

			for (int i = 0; i < size; i++)
			{
				float sumsq = 0.0f;
				int count = 0;

				for (int k = std::max(0, i - rms_window + 1); k <= i; k++)
				{
					sumsq += occ_alpha[k] * occ_alpha[k];
					count++;
				}

				occ_alpha_rms[i] = (count > 0) ? std::sqrt(sumsq / count) : 0.0f;
			}

			SetupNextPlotView(display_window_changed);
			if (ImPlot::BeginPlot("Occipital Alpha Avg", ImVec2(-1, PLOT_HEIGHT), PLOT_FLAGS))
			{
				ImPlot::SetupAxes("sec", "uV", PLOT_AXIS_FLAGS, PLOT_AXIS_FLAGS);
				ImPlot::SetNextLineStyle(SIGNAL_LINE_COLOR, SIGNAL_LINE_WEIGHT);
				ImPlot::PlotLine("Occ Alpha RMS",occ_alpha_rms.data(),occ_alpha_rms.size(), DT,WINDOW_SEC * iteration,ImPlotItemFlags_NoLegend);
				ImPlot::EndPlot();
			}

			ImGui::End();
		}

		if (evaluate && !show_main_window && show_theta_beta_ratio_window)
		{
			std::vector<double> local_ratio;
			int iteration;
			{
				std::lock_guard<std::mutex> ratio_lock(g_theta_beta_ratio.mtx);
				local_ratio = g_theta_beta_ratio.points;
			}
			{
				std::lock_guard<std::mutex> disp_lock(g_disp_iteration.mtx);
				iteration = g_disp_iteration.integer;
			}

			ImGui::Begin("Theta/Beta Power Ratio (CH1, CH3, CH5)", &show_theta_beta_ratio_window);

			const bool display_window_changed = HasDisplayWindowChanged("Theta/Beta Power Ratio (CH1, CH3, CH5)", iteration);
			SetupNextPlotView(display_window_changed);
			if (ImPlot::BeginPlot("Theta/Beta Power Ratio (CH1, CH3, CH5)", ImVec2(-1, PLOT_HEIGHT), PLOT_FLAGS))
			{
				ImPlot::SetupAxes("sec", "theta/beta", PLOT_AXIS_FLAGS, PLOT_AXIS_FLAGS);
				ImPlot::SetNextLineStyle(SIGNAL_LINE_COLOR, SIGNAL_LINE_WEIGHT);
				ImPlot::PlotLine("Theta/Beta CH1 CH3 CH5", local_ratio.data(), local_ratio.size(), DT, WINDOW_SEC * iteration, ImPlotItemFlags_NoLegend);
				ImPlot::EndPlot();
			}

			ImGui::End();
		}

		if (evaluate && !show_main_window && ssvep)			//SSVEP stimulation
		{

			const float MAX_ALPHA = 1.0f;
			const float MIN_ALPHA = 0.f;

			float currentTime = ImGui::GetTime();

			// Calculate the factor [0, 1] based on time and frequency
			float blinkFactor = round((std::sin(currentTime * 2.0f * PI * ssvep_frequency) + 1.0f) * 0.5f);

			ImVec4 baseColor = ImVec4(1.0f, 1.0f, 1.0f, blinkFactor); //white
			

			ImU32 blinkingColor = ImGui::GetColorU32(baseColor);

			// 4. Drawing the Rectangle
			ImVec2 rect_min = ImVec2(50, 150);
			ImVec2 rect_max = ImVec2(250, 350);

			ImGui::Begin("SSVEP Stimulation");
			ImDrawList* draw_list = ImGui::GetWindowDrawList();
			draw_list->AddRectFilled(rect_min, rect_max, blinkingColor);
			draw_list->AddRect(rect_min, rect_max, ImGui::GetColorU32(IM_COL32_BLACK), 0.0f, 0, 2.0f);
			
			ImGui::InputFloat("ssvep frequency", &ssvep_frequency, 0.1f, 1.0f);

			ImGui::End();
		}


		if (show_main_window)
		{
			ImGui::SetNextWindowSize(ImVec2(320.0f, 280.0f), ImGuiCond_FirstUseEver);
			ImGui::Begin("Inicialization", &show_main_window);
			ImGui::Text("Hello from another window!");

			if (ImGui::Button("Begin", ImVec2(100.0f, 50.0f)))
			{
				evaluate = true;
				show_main_window = false;
			}

			ImGui::Separator();

			ImGui::Checkbox("Show channel data", &show_raw_window);
			ImGui::Checkbox("Show filtered alpha wave", &show_alpha_window);
			ImGui::Checkbox("Show filtered theta wave", &show_theta_window);
			ImGui::Checkbox("Show filtered beta wave", &show_beta_window);
			ImGui::Checkbox("Show Occipital Alpha Avg",&show_occ_alpha_window);
			ImGui::Checkbox("Show Theta/Beta Power Ratio", &show_theta_beta_ratio_window);

			ImGui::Checkbox("SSVEP measurement", &ssvep);
			ImGui::End();
		}

		std::this_thread::sleep_for(std::chrono::duration<double>(targetFrameTime));
	}

private:
	bool show_demo_window = false;
	bool show_main_window = true;
	bool show_alpha_window = false;
	bool show_theta_window = false;
	bool show_beta_window = false;
	bool show_occ_alpha_window = false;									
	bool show_theta_beta_ratio_window = false;
	bool show_raw_window = false;
	bool evaluate = false;
	float ssvep_frequency = 5.0f;
public:
	bool ssvep = false;
};

static bool Find_peak(const std::vector<float>& data, unsigned int idx) {
	static int last_peak_idx = -1000;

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
	const int refractory_samples = 12; // kb. 48 ms @ 250 Hz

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

static double find_band_f(const std::vector<float>& ext_data, double fs, double band_low, double band_high, const char* label, bool use_ssvep_range = false) {
	std::vector<float> data = ext_data;
	int N = data.size();

	if (N <= 0) {
		return -1;
	}

	for (int i = 0; i < N*3; i++) {
		data.push_back(0.0f);
	}

	N = data.size();
	
	// Allocate KISS FFT config
	kiss_fft_cfg cfg = kiss_fft_alloc(N, false, nullptr, nullptr);
	if (!cfg) {
		std::cerr << "Failed to allocate kiss_fft config" << std::endl;
		return 0.0;
	}

	// Prepare input and output buffers (complex)
	std::vector<kiss_fft_cpx> in(N);
	std::vector<kiss_fft_cpx> out(N);

	// Fill input, real samples, imag = 0
	for (int i = 0; i < N; i++) {
		double w = 0.5 * (1.0 - cos(2.0 * PI * i / (N - 1)));
		in[i].r = static_cast<float>(data[i] * w);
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

	bool ssvep_enabled = false;
	{
		std::lock_guard<std::mutex> lock(g_ssvep_enable.mtx);
		ssvep_enabled = g_ssvep_enable.boolean;
	}

	int margin_low = 0;
	int margin_high = 0;

	if (ssvep_enabled && use_ssvep_range)
	{
		margin_low = 0;
		margin_high = 100;
	}
	else
	{
		margin_low = static_cast<int>(band_low / freqRes);
		margin_high = static_cast<int>(band_high / freqRes);
	}
	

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

static double find_alpha_f(const std::vector<float>& ext_data, double fs) {
	return find_band_f(ext_data, fs, f_alpha_low, f_alpha_high, "Alpha", true);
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
	const char delimiter = (line.find(';') != std::string::npos) ? ';' : ',';

	while (std::getline(ss, cell, delimiter))
	{
		if (cell.empty())
			continue;

		try
		{
			row.push_back(std::stof(cell));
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

static void UpdateThetaBetaRatio(
	const std::array<float, 8>& theta_sample,
	const std::array<float, 8>& beta_sample,
	int output_index,
	std::array<double, 250>& theta_power_window,
	std::array<double, 250>& beta_power_window,
	int& power_window_index,
	int& power_window_count,
	double& theta_power_sum,
	double& beta_power_sum)
{
	double theta_power = 0.0;
	double beta_power = 0.0;
	const int ratio_channels[] = { 0, 2, 4 }; // CH1, CH3, CH5
	for (int ch : ratio_channels)
	{
		theta_power += theta_sample[ch] * theta_sample[ch];
		beta_power += beta_sample[ch] * beta_sample[ch];
	}
	theta_power /= 3.0;
	beta_power /= 3.0;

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
	const double ratio = theta_avg_power / (beta_avg_power + 1e-6);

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
	std::atomic<double> alpha_f{ f_alpha_center };
	std::atomic<bool> alpha_thread_running{ false };
	std::array<Iir::Butterworth::BandPass<4>, 8> alpha_filters;
	std::array<Iir::Butterworth::BandPass<4>, 8> theta_filters;
	std::array<Iir::Butterworth::BandPass<4>, 8> beta_filters;
	std::vector<float> posterior_trace;
	std::vector<float> theta_trace;
	std::vector<float> beta_trace;
	std::array<double, 250> theta_power_window{};
	std::array<double, 250> beta_power_window{};
	int power_window_index = 0;
	int power_window_count = 0;
	double theta_power_sum = 0.0;
	double beta_power_sum = 0.0;

	AcquisitionState(double sampling_rate, int phase_shift_degrees = 0)
		: phase_shift(phase_shift_degrees),
		posterior_trace(fft_sample_size, 0.0f),
		theta_trace(fft_sample_size, 0.0f),
		beta_trace(fft_sample_size, 0.0f)
	{
		for (int ch = 0; ch < 8; ch++)
		{
			alpha_filters[ch].setup(sampling_rate, f_alpha_center, filter_with);
			theta_filters[ch].setup(sampling_rate, f_theta_center, f_theta_width);
			beta_filters[ch].setup(sampling_rate, f_beta_center, f_beta_width);
		}
	}
};

static void InitializeAcquisitionBuffers()
{
	g_disp_iteration.integer = 0;
	InitializeSharedData(g_data_raw);
	InitializeSharedData(g_data);
	InitializeSharedData(g_data_theta);
	InitializeSharedData(g_data_beta);
	InitializeSharedVector(g_theta_beta_ratio);
}

static void ProcessSample(const std::array<float, 8>& sample, AcquisitionState& state, bool async_frequency_update)
{
	const int iteration = state.iteration;

	{
		std::lock_guard<std::mutex> raw_lock(g_data_raw.mtx);
		for (int i = 0; i < 8; ++i)
			g_data_raw.data[i][iteration] = sample[i];
	}

	std::array<float, 8> filtered_sample{};
	std::array<float, 8> theta_sample{};
	std::array<float, 8> beta_sample{};
	for (int i = 0; i < 8; ++i)
	{
		filtered_sample[i] = state.alpha_filters[i].filter(sample[i]);
		theta_sample[i] = state.theta_filters[i].filter(sample[i]);
		beta_sample[i] = state.beta_filters[i].filter(sample[i]);
	}

	{
		std::lock_guard<std::mutex> filt_lock(g_data.mtx);
		for (int i = 0; i < 8; ++i)
			g_data.data[i][iteration] = filtered_sample[i];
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

	UpdateThetaBetaRatio(theta_sample, beta_sample, iteration, state.theta_power_window, state.beta_power_window,
		state.power_window_index, state.power_window_count, state.theta_power_sum, state.beta_power_sum);

	state.theta_trace[iteration] = 0.0f;
	state.beta_trace[iteration] = 0.0f;
	for (int i = 0; i < 8; ++i)
	{
		state.theta_trace[iteration] += theta_sample[i];
		state.beta_trace[iteration] += beta_sample[i];
	}
	state.theta_trace[iteration] /= 8.0f;
	state.beta_trace[iteration] /= 8.0f;

	const float posterior_alpha = (filtered_sample[5] + filtered_sample[6] + filtered_sample[7]) / 3.0f;
	state.posterior_trace[iteration] = posterior_alpha;

	{
		std::lock_guard<std::mutex> points_lock(g_points.mtx);
		if (!g_points.points.empty() && g_points.points.front() == static_cast<double>(iteration))
			g_points.points.erase(g_points.points.begin());
	}

	if (state.init_flag && !state.peak_detected)
		state.peak_detected = Find_peak(state.posterior_trace, iteration);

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

	if (iteration == fft_sample_size - 1)
	{
		if (!state.init_flag)
			state.init_flag = true;

		state.iteration = 0;

		if (!async_frequency_update)
		{
			std::lock_guard<std::mutex> disp_lock(g_disp_iteration.mtx);
			g_disp_iteration.integer++;

			state.alpha_f.store(find_alpha_f(state.posterior_trace, FS));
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
			std::thread([&state]() {
				const std::vector<float> posterior_trace = state.posterior_trace;
				const std::vector<float> theta_trace = state.theta_trace;
				const std::vector<float> beta_trace = state.beta_trace;
				const double result = find_alpha_f(posterior_trace, FS);
				state.alpha_f.store(result);
				find_theta_f(theta_trace, FS);
				find_beta_f(beta_trace, FS);
				state.alpha_thread_running.store(false);
				}).detach();
		}
	}
	else
	{
		state.iteration++;
	}

	{
		std::lock_guard<std::mutex> int_lock(g_int.mtx);
		g_int.integer = state.iteration % fft_sample_size;
	}
}

static bool IsEscPressed()
{
	if (!_kbhit())
		return false;

	const int key = _getch();
	if (key == 27)
	{
		std::cout << "ESC pressed. Exiting loop.\n";
		g_running = false;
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

		const std::vector<int> eeg_channels = BoardShim::get_eeg_channels(MINDROVE_BOARD_ID);
		if (eeg_channels.size() < 8)
		{
			std::cerr << "MindRove board returned fewer than 8 EEG channels." << std::endl;
			g_running = false;
			return;
		}

		AcquisitionState state(FS);

		board.prepare_session();
		session_prepared = true;
		board.start_stream();
		stream_started = true;

		std::cout << "MindRove stream started." << std::endl;

		while (g_running)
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

			for (int sample_index = 0; sample_index < sample_count && g_running; ++sample_index)
			{
				std::array<float, 8> sample{};
				for (int ch = 0; ch < 8; ++ch)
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
		std::cerr << "MindRove error: " << ex.what() << std::endl;
		if (stream_started)
			board.stop_stream();
		if (session_prepared)
			board.release_session();
		g_running = false;
	}
	catch (const std::exception& ex)
	{
		std::cerr << "MindRove std::exception: " << ex.what() << std::endl;
		if (stream_started)
			board.stop_stream();
		if (session_prepared)
			board.release_session();
		g_running = false;
	}
}

void Data_aquisition()
{
	if (g_source == Source::MINDROVE)
	{
		InitializeAcquisitionBuffers();
		RunMindRoveAcquisition();               // az FS-t a MindRove agban a get_sampling_rate szerint allitja
		return;
	}

	// CSV / TEST: 250 Hz-es rogzitett/szintetikus jel. (Unicorn a sajat againkban allitja.)
	SetSamplingRate(250.0f);

	float t = 0.0f;
	int iteration = 0;
	bool peak_detected = false;
	bool init_flag = false;
	int phase_counter = -1;
	int phase_shift = 0;
	g_disp_iteration.integer = 0;
	std::atomic<double> alpha_f = f_alpha_center;

	std::thread alpha_thread;
	std::atomic<bool> alpha_thread_running{ false };

	// külön alpha filter minden csatornára
	std::array<Iir::Butterworth::BandPass<4>, 8> alpha_filters;
	std::array<Iir::Butterworth::BandPass<4>, 8> theta_filters;
	std::array<Iir::Butterworth::BandPass<4>, 8> beta_filters;
	for (int ch = 0; ch < 8; ch++)
	{
		alpha_filters[ch].setup(FS, f_alpha_center, filter_with);
		theta_filters[ch].setup(FS, f_theta_center, f_theta_width);
		beta_filters[ch].setup(FS, f_beta_center, f_beta_width);
	}
	InitializeSharedData(g_data_raw);
	InitializeSharedData(g_data);
	InitializeSharedData(g_data_theta);
	InitializeSharedData(g_data_beta);
	InitializeSharedVector(g_theta_beta_ratio);
	std::vector<float> posterior_trace(fft_sample_size, 0.0f);
	std::array<double, 250> theta_power_window{};
	std::array<double, 250> beta_power_window{};
	int power_window_index = 0;
	int power_window_count = 0;
	double theta_power_sum = 0.0;
	double beta_power_sum = 0.0;
	std::vector<float> theta_trace(fft_sample_size, 0.0f);
	std::vector<float> beta_trace(fft_sample_size, 0.0f);
	
	if (g_source == Source::CSV)
	{
		std::ifstream file(CSV_FILE_PATH);
		if (!file.is_open()) {
			std::cerr << "Error opening CSV file: " << CSV_FILE_PATH << "\n";
			g_running = false;
			return;
		}

		std::cout << "Reading CSV file: " << CSV_FILE_PATH << std::endl;
		std::string line;
		size_t csv_rows_read = 0;
		size_t csv_rows_skipped = 0;
		bool first_csv_row = true;

		while (g_running && std::getline(file, line))
		{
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

			{
				std::lock_guard<std::mutex> raw_lock(g_data_raw.mtx);
				for (int i = 0; i < 8; ++i)
					g_data_raw.data[i][iteration] = sample[i];
			}

			std::array<float, 8> filtered_sample{};
			std::array<float, 8> theta_sample{};
			std::array<float, 8> beta_sample{};
			for (int i = 0; i < 8; ++i)
			{
				filtered_sample[i] = alpha_filters[i].filter(sample[i]);
				theta_sample[i] = theta_filters[i].filter(sample[i]);
				beta_sample[i] = beta_filters[i].filter(sample[i]);
			}

			{
				std::lock_guard<std::mutex> filt_lock(g_data.mtx);
				for (int i = 0; i < 8; ++i)
					g_data.data[i][iteration] = filtered_sample[i];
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
			UpdateThetaBetaRatio(theta_sample, beta_sample, iteration, theta_power_window, beta_power_window, power_window_index, power_window_count, theta_power_sum, beta_power_sum);

			theta_trace[iteration] = 0.0f;
			beta_trace[iteration] = 0.0f;
			for (int i = 0; i < 8; ++i)
			{
				theta_trace[iteration] += theta_sample[i];
				beta_trace[iteration] += beta_sample[i];
			}
			theta_trace[iteration] /= 8.0f;
			beta_trace[iteration] /= 8.0f;

			const float posterior_alpha =
				(filtered_sample[5] + filtered_sample[6] + filtered_sample[7]) / 3.0f;

			posterior_trace[iteration] = posterior_alpha;

			{
				std::lock_guard<std::mutex> points_lock(g_points.mtx);
				if (!g_points.points.empty() &&
					g_points.points.front() == static_cast<double>(iteration))
				{
					g_points.points.erase(g_points.points.begin());
				}
			}

			if (init_flag && !peak_detected)
				peak_detected = Find_peak(posterior_trace, iteration);

			if (peak_detected)
			{
				if (phase_counter == -1)
				{
					double step_time = 1.0 / FS;
					double angular_frequency_rad = 2.0 * PI * alpha_f.load();
					double angular_frequency = angular_frequency_rad * 180.0 / PI;
					double phase_per_step = angular_frequency * step_time;

					if (phase_shift != 0)
						phase_counter = static_cast<int>(
							std::round(static_cast<double>(phase_shift) / phase_per_step)
							);
					else
						phase_counter = 0;
				}
				else
				{
					phase_counter--;
				}

				if (phase_counter == 0)
				{
					std::lock_guard<std::mutex> points_lock(g_points.mtx);
					if (iteration > 1)
						g_points.points.push_back(static_cast<double>(iteration));

					peak_detected = false;
					phase_counter = -1;
				}
			}

			if (iteration == fft_sample_size - 1)
			{
				if (!init_flag)
					init_flag = true;

				iteration = 0;

				{
					std::lock_guard<std::mutex> disp_lock(g_disp_iteration.mtx);
					g_disp_iteration.integer++;
				}

				alpha_f.store(find_alpha_f(posterior_trace, FS));
				find_theta_f(theta_trace, FS);
				find_beta_f(beta_trace, FS);
			}
			else
			{
				iteration++;
			}

			{
				std::lock_guard<std::mutex> int_lock(g_int.mtx);
				g_int.integer = iteration % fft_sample_size;
			}

			std::this_thread::sleep_for(std::chrono::milliseconds(4));
		}

		std::cout << "CSV finished. Rows read: " << csv_rows_read
			<< ", skipped: " << csv_rows_skipped << std::endl;
		g_running = false;
	}
	else if (g_source == Source::TEST)
	{
		while (g_running)
		{
			std::vector<float> sample(8, 0.0f);

			float block_time = std::fmod(t, 40.0f);
			bool eyes_closed = (block_time < 10.0f) || (block_time >= 20.0f && block_time < 30.0f);

			for (int ch = 0; ch < 8; ch++)
			{
				float base_noise = ((rand() % 1000) / 1000.0f - 0.5f) * 8.0f;
				float theta = 6.0f * std::sin(2.0f * PI * 6.0f * t);
				float beta = 4.0f * std::sin(2.0f * PI * 20.0f * t);

				bool posterior = (ch >= 5); // CH6-CH8

				float alpha_amp = 0.0f;
				if (posterior)
					alpha_amp = eyes_closed ? 45.0f : 10.0f;
				else
					alpha_amp = eyes_closed ? 8.0f : 5.0f;

				float alpha = alpha_amp * std::sin(2.0f * PI * 10.0f * t);
				sample[ch] = alpha + theta + beta + base_noise;
			}

			{
				std::lock_guard<std::mutex> raw_lock(g_data_raw.mtx);
				for (int i = 0; i < 8; ++i)
					g_data_raw.data[i][iteration] = sample[i];
			}

			std::array<float, 8> filtered_sample{};
			std::array<float, 8> theta_sample{};
			std::array<float, 8> beta_sample{};
			for (int i = 0; i < 8; ++i)
			{
				filtered_sample[i] = alpha_filters[i].filter(sample[i]);
				theta_sample[i] = theta_filters[i].filter(sample[i]);
				beta_sample[i] = beta_filters[i].filter(sample[i]);
			}

			{
				std::lock_guard<std::mutex> filt_lock(g_data.mtx);
				for (int i = 0; i < 8; ++i)
					g_data.data[i][iteration] = filtered_sample[i];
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
			UpdateThetaBetaRatio(theta_sample, beta_sample, iteration, theta_power_window, beta_power_window, power_window_index, power_window_count, theta_power_sum, beta_power_sum);

			theta_trace[iteration] = 0.0f;
			beta_trace[iteration] = 0.0f;
			for (int i = 0; i < 8; ++i)
			{
				theta_trace[iteration] += theta_sample[i];
				beta_trace[iteration] += beta_sample[i];
			}
			theta_trace[iteration] /= 8.0f;
			beta_trace[iteration] /= 8.0f;

			const float posterior_alpha =
				(filtered_sample[5] + filtered_sample[6] + filtered_sample[7]) / 3.0f;

			posterior_trace[iteration] = posterior_alpha;

			{
				std::lock_guard<std::mutex> points_lock(g_points.mtx);
				if (!g_points.points.empty() &&
					g_points.points.front() == static_cast<double>(iteration))
				{
					g_points.points.erase(g_points.points.begin());
				}
			}

			if (init_flag && !peak_detected)
				peak_detected = Find_peak(posterior_trace, iteration);

			if (peak_detected)
			{
				if (phase_counter == -1)
				{
					double step_time = 1.0 / FS;
					double angular_frequency_rad = 2.0 * PI * alpha_f.load();
					double angular_frequency = angular_frequency_rad * 180.0 / PI;
					double phase_per_step = angular_frequency * step_time;

					if (phase_shift != 0)
						phase_counter = static_cast<int>(
							std::round(static_cast<double>(phase_shift) / phase_per_step)
							);
					else
						phase_counter = 0;
				}
				else
				{
					phase_counter--;
				}

				if (phase_counter == 0)
				{
					std::lock_guard<std::mutex> points_lock(g_points.mtx);
					if (iteration > 1)
						g_points.points.push_back(static_cast<double>(iteration));

					peak_detected = false;
					phase_counter = -1;
				}
			}

			if (iteration == fft_sample_size - 1)
			{
				if (!init_flag)
					init_flag = true;

				iteration = 0;

				if (!alpha_thread_running.load())
				{
					{
						std::lock_guard<std::mutex> disp_lock(g_disp_iteration.mtx);
						g_disp_iteration.integer++;
					}

					alpha_thread_running.store(true);
					alpha_thread = std::thread([&alpha_thread_running, &alpha_f, posterior_trace, theta_trace, beta_trace]() {
						double result = find_alpha_f(posterior_trace, FS);
						alpha_f.store(result);
						find_theta_f(theta_trace, FS);
						find_beta_f(beta_trace, FS);
						alpha_thread_running.store(false);
						});
					alpha_thread.detach();
				}
			}
			else
			{
				iteration++;
			}

			{
				std::lock_guard<std::mutex> int_lock(g_int.mtx);
				g_int.integer = iteration % fft_sample_size;
			}

			t += DT;
			std::this_thread::sleep_for(std::chrono::milliseconds(4));
		}
		}
	else
	{
		std::cout << "Unicorn Acquisition Example" << std::endl;
		std::cout << "---------------------------" << std::endl << std::endl;

		// Variable to store error codes.
		int errorCode = UNICORN_ERROR_SUCCESS;

		// Structure that holds the handle for the currecnt session.
		UNICORN_HANDLE deviceHandle = 0;

		try
		{
			// Get available devices.
			//-------------------------------------------------------------------------------------

			// Get number of available devices.
			unsigned int availableDevicesCount = 0;
			errorCode = UNICORN_GetAvailableDevices(NULL, &availableDevicesCount, TRUE);
			HandleError(errorCode);

			if (availableDevicesCount < 1)
			{
				std::cout << "No device available. Please pair with a Unicorn device first.";
				errorCode = UNICORN_ERROR_GENERAL_ERROR;
				HandleError(errorCode);
			}

			//Get available device serials.
			UNICORN_DEVICE_SERIAL* availableDevices = new UNICORN_DEVICE_SERIAL[availableDevicesCount];
			errorCode = UNICORN_GetAvailableDevices(availableDevices, &availableDevicesCount, TRUE);
			HandleError(errorCode);

			//Print available device serials.
			std::cout << "Available devices:" << std::endl;
			for (unsigned int i = 0; i < availableDevicesCount; i++)
			{
				std::cout << "#" << i << ": " << availableDevices[i] << std::endl;
			}

			// Request device selection.
			std::cout << "\nSelect device by ID #";
			unsigned int deviceId;
			std::cin >> deviceId;
			if (deviceId >= availableDevicesCount || deviceId < 0)
				errorCode = UNICORN_ERROR_GENERAL_ERROR;

			HandleError(errorCode);

			// Open selected device.
			//-------------------------------------------------------------------------------------
			std::cout << "Trying to connect to '" << availableDevices[deviceId] << "'." << std::endl;
			errorCode = UNICORN_OpenDevice(availableDevices[deviceId], &deviceHandle);

			HandleError(errorCode);
			std::cout << "Connected to '" << availableDevices[deviceId] << "'." << std::endl;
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

				// Construct alpha filter
				std::array<Iir::Butterworth::BandPass<4>, 8> alpha_filters;
				std::array<Iir::Butterworth::BandPass<4>, 8> theta_filters;
				std::array<Iir::Butterworth::BandPass<4>, 8> beta_filters;
				for (int ch = 0; ch < 8; ch++)
				{
					alpha_filters[ch].setup((double)samplingRate, f_alpha_center, filter_with);
					theta_filters[ch].setup((double)samplingRate, f_theta_center, f_theta_width);
					beta_filters[ch].setup((double)samplingRate, f_beta_center, f_beta_width);
				}
			

				bool peak_detected = false;
				int phase_counter = -1;

				// Acquisition loop.
				//-------------------------------------------------------------------------------------
				while (g_running)
				{
					if (_kbhit()) {
						int ch = _getch();
						if (ch == 27) {
							std::cout << "ESC pressed. Exiting loop.\n";
							g_running = false;
							break;
						}
					}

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

					// 3) 8 külön alpha filterrel szűrés
					std::array<float, 8> filtered_sample{};
					std::array<float, 8> theta_sample{};
					std::array<float, 8> beta_sample{};
					for (int i = 0; i < 8; ++i)
					{
						filtered_sample[i] = alpha_filters[i].filter(channel_buffer[i]);
						theta_sample[i] = theta_filters[i].filter(channel_buffer[i]);
						beta_sample[i] = beta_filters[i].filter(channel_buffer[i]);
					}

					// 4) Raw buffer frissítése
					{
						std::lock_guard<std::mutex> raw_lock(g_data_raw.mtx);
						for (int i = 0; i < 8; ++i)
							g_data_raw.data[i][iteration] = channel_buffer[i];
					}

					// 5) Szűrt buffer frissítése
					{
						std::lock_guard<std::mutex> filt_lock(g_data.mtx);
						for (int i = 0; i < 8; ++i)
							g_data.data[i][iteration] = filtered_sample[i];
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
					UpdateThetaBetaRatio(theta_sample, beta_sample, iteration, theta_power_window, beta_power_window, power_window_index, power_window_count, theta_power_sum, beta_power_sum);

					theta_trace[iteration] = 0.0f;
					beta_trace[iteration] = 0.0f;
					for (int i = 0; i < 8; ++i)
					{
						theta_trace[iteration] += theta_sample[i];
						beta_trace[iteration] += beta_sample[i];
					}
					theta_trace[iteration] /= 8.0f;
					beta_trace[iteration] /= 8.0f;

					// 6) Posterior (CH6-CH7-CH8) átlagolt alpha jel
					const float posterior_alpha =
						(filtered_sample[5] + filtered_sample[6] + filtered_sample[7]) / 3.0f;

					posterior_trace[iteration] = posterior_alpha;

					// 7) Régi peak index kiforgatása
					{
						std::lock_guard<std::mutex> points_lock(g_points.mtx);
						if (!g_points.points.empty() &&
							g_points.points.front() == static_cast<double>(iteration))
						{
							g_points.points.erase(g_points.points.begin());
						}
					}

					// 8) Peak detektálás a posterior jelből
					if (init_flag && !peak_detected)
						peak_detected = Find_peak(posterior_trace, iteration);

					if (peak_detected)
					{
						if (phase_counter == -1)
						{
							double step_time = 1.0 / FS;
							double angular_frequency_rad = 2.0 * PI * alpha_f.load();
							double angular_frequency = angular_frequency_rad * 180.0 / PI;
							double phase_per_step = angular_frequency * step_time;

							if (phase_shift != 0)
								phase_counter = static_cast<int>(
									std::round(static_cast<double>(phase_shift) / phase_per_step)
									);
							else
								phase_counter = 0;
						}
						else
						{
							phase_counter--;
						}

						if (phase_counter == 0)
						{
							std::lock_guard<std::mutex> points_lock(g_points.mtx);
							if (iteration > 1)
								g_points.points.push_back(static_cast<double>(iteration));

							peak_detected = false;
							phase_counter = -1;
						}
					}

					// 9) FFT-alapú alpha freki frissítés
					if (iteration == fft_sample_size - 1)
					{
						if (!init_flag)
							init_flag = true;

						iteration = 0;

						{
							std::lock_guard<std::mutex> disp_lock(g_disp_iteration.mtx);
							g_disp_iteration.integer++;
						}

						alpha_f.store(find_alpha_f(posterior_trace, FS));
						find_theta_f(theta_trace, FS);
						find_beta_f(beta_trace, FS);
					}
					else
					{
						iteration++;
					}

					// 10) Aktuális index publikálása a GUI felé
					{
						std::lock_guard<std::mutex> int_lock(g_int.mtx);
						g_int.integer = iteration % fft_sample_size;
					}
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

			// Free memory of the device buffer if necessary.
			if (availableDevices != NULL)
			{
				delete[] availableDevices;
				availableDevices = NULL;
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
	std::thread t1(Data_aquisition);

	GUI11();

	g_running = false;

	if (t1.joinable())
		t1.join();

	std::cout << "Join the Line:\n";
	std::cout << "Wait for 5 seconds\n";

	return 0;
}
