# -*- coding: utf-8 -*-
"""
Created on Sat May 17 16:25:59 2025

@author: didar
"""




#Ben before starting running the code type %matplotlib qt in the command and press enter, without it the plot won't show up


import serial
import time
import numpy as np
import matplotlib.pyplot as plt
from collections import deque
import matplotlib.widgets
import mpl_toolkits.axes_grid1
from matplotlib.animation import FuncAnimation
import threading

# temperature teup
COM_PORT = 'COM8' #This it usb port
BAUD_RATE = 115200 #this is device specific dont change it Ben
TARGET_TEMP = 36.2 # this is the temperature you want to reach fo heatshock
MAX_HEATER_TEMP = 85.0 #this is the MAX temp for the heater
SAFETY_MARGIN = 1.0  # Start cooling below max

# PID Parameters 
Kp = 6.0 #default parameters 3.0, 0.01, 3.0
Ki = 0.1
Kd = 4.0  #slowing to prevent overshoot
integral = 0.0
prev_error = 0.0
constant = 0#MAX_HEATER_TEMP - 39.5
# SERIAL CONNECTION
try:
    ser = serial.Serial(COM_PORT, BAUD_RATE, timeout=2)
    time.sleep(2)
    print(f"✅ Connected to TC300 on {COM_PORT}")
except Exception as e:
    print(f"❌ Error: Could not connect to TC300 - {e}")
    raise SystemExit()

def send_command(command):
    try:
        ser.write((command + '\r').encode())
        time.sleep(0.1)
        response = ser.readline().decode().strip().lstrip(">")
        print(f"🔹 Sent: {command} | 🔸 Received: {response}")
        return response
    except Exception as e:
        print(f"❌ Error sending command '{command}': {e}")
        return "ERROR"

def get_temperature(channel):
    response = send_command(f"TACT{channel}?")
    try:
        return float(response)
    except:
        return None

def emergency_shutdown():
    try:
        print("🛑  Max heater temp reached. Shutting down.")
        ser.write(b"TSET1=0\r")
        time.sleep(0.05)
        ser.write(b"EN1=0\r")
    except:
        print("❌ Error during emergency shutdown.")

def set_temperature(channel, temp):
    temp_value = int(temp * 10)
    send_command(f"EN{channel}=0")
    time.sleep(0.1)
    send_command(f"EN{channel}=1")
    time.sleep(0.1)
    send_command(f"TSET{channel}={temp_value}")

def turn_off_heater():
    set_temperature(1, 0)

# PLOTTING SETUP 
fig, ax = plt.subplots(figsize=(9, 6))
time_points = deque(maxlen=600)
ch1_temps = deque(maxlen=600)
ch2_temps = deque(maxlen=600)
set_temps = deque(maxlen=600)
start_time = time.time()
heating_phase = False

line1, = ax.plot([], [], 'r-', label="CH1 (Heater)")
line2, = ax.plot([], [], 'b-', label="CH2 (Medium)")
line3, = ax.plot([], [], 'k--', label="Setpoint")
ax.axhline(TARGET_TEMP, color="green", linestyle="--", label="Target HeatShock °C")
ax.set_xlabel("Time (s)")
ax.set_ylabel("Temperature (°C)")
ax.set_title("Live Temperature Control with PID - Heat Shock Experiment")
ax.legend()
ax.grid(True)

class Player(FuncAnimation):
    def __init__(self, fig, func, frames=None, init_func=None, mini=0, maxi=100, pos=(0.125, 0.92), **kwargs):
        self.i = 0
        self.min = mini
        self.max = maxi
        self.runs = False
        self.fig = fig
        self.func = func
        self.setup(pos)
        super().__init__(fig, self.update, frames=self.play(), init_func=init_func, **kwargs)

    def play(self):
        while True:
            if self.runs:
                self.i = (self.i + 1) % self.max
                yield self.i
            else:
                yield self.i

    def start(self, event=None):
        self.runs = True
        self.event_source.start()

    def stop(self, event=None):
        self.runs = False
        self.event_source.stop()

    def setup(self, pos):
        playerax = self.fig.add_axes([pos[0], pos[1], 0.64, 0.04])
        divider = mpl_toolkits.axes_grid1.make_axes_locatable(playerax)
        fax = divider.append_axes("right", size="80%", pad=0.05)
        self.button_start = matplotlib.widgets.Button(playerax, label='▶ Start')
        self.button_stop = matplotlib.widgets.Button(fax, label='■ Stop')
        self.button_start.on_clicked(self.start_heating)
        self.button_stop.on_clicked(self.stop_heating)

    def start_heating(self, event=None):
        global heating_phase, integral, prev_error, ser
        
        if not ser.is_open:
            try:
                ser = serial.Serial(COM_PORT, BAUD_RATE, timeout=2)
                time.sleep(2)
                print(f"✅ Reconnected to TC300 on {COM_PORT}")
            except Exception as e:
                print(f"❌ Error reconnecting to TC300: {e}")
                return           
        heating_phase = True
        integral = 0.0
        prev_error = 0.0
        print("[DEBUG] Heating started.")
        self.start()

    def stop_heating(self, event=None):
        global heating_phase
        heating_phase = False
        turn_off_heater()
        ser.close()
        print("[DEBUG] Heating stopped.")
        self.stop()

    def update(self, i):
        self.func(i)
        plt.pause(0.01)
        return self.fig,

def update(i):
    global heating_phase, integral, prev_error
    elapsed_time = time.time() - start_time
    temp_ch1 = get_temperature(1)
    temp_ch2 = get_temperature(2)

    if temp_ch1:
        print(f" CH1 Heater Sensor: {temp_ch1:.2f}°C")
    if temp_ch2:
        print(f" CH2 External Sensor: {temp_ch2:.2f}°C")

    if temp_ch1 and temp_ch1 >= MAX_HEATER_TEMP:
        emergency_shutdown()
        return

    if heating_phase:
        if temp_ch2:
            error = TARGET_TEMP - temp_ch2
            integral += error
            derivative = error - prev_error

            raw_output = Kp * error + Ki * integral + Kd * derivative
            set_temp = TARGET_TEMP + raw_output
            set_temp = min(set_temp, MAX_HEATER_TEMP - SAFETY_MARGIN)
  
            prev_error = error
            #set_temp = min((TARGET_TEMP + output + constant), MAX_HEATER_TEMP - SAFETY_MARGIN)
            print(f"[PID] error={error:.2f}, raw_output={raw_output:.2f}, set_temp={set_temp:.2f}")
            #set_temperature(1, set_temp)
            
            if temp_ch1 and temp_ch1 > set_temp:
                print(f"[LOGIC] Heater OFF: CH1={temp_ch1:.2f}°C > set_temp={set_temp:.2f}°C")
                send_command("EN1=0")  
            elif temp_ch2 >= TARGET_TEMP + 1:
                print("[LIMIT] CH2 exceeded target. Turning heater off.")
                send_command("EN1=0")
            #elif temp_ch2 < TARGET_TEMP + 0.2:
            #    print("[LIMIT] CH2 below target. Forcing heater on.")
                #set_temperature(1, set_temp)
            else:
                set_temperature(1, set_temp)

        else:
            set_temperature(1, min(TARGET_TEMP + 2, MAX_HEATER_TEMP - SAFETY_MARGIN))
            set_temp = TARGET_TEMP + 2
    else:
        set_temp = 0

    time_points.append(elapsed_time)
    ch1_temps.append(temp_ch1 or ch1_temps[-1] if ch1_temps else 0)
    ch2_temps.append(temp_ch2 or ch2_temps[-1] if ch2_temps else 0)
    set_temps.append(set_temp)

    line1.set_data(time_points, ch1_temps)
    line2.set_data(time_points, ch2_temps)
    line3.set_data(time_points, set_temps)
    #ax.set_xlim(max(0, elapsed_time - 100), elapsed_time + 20)
    ax.set_xlim(0, elapsed_time + 20)
    ax.set_ylim(5, 90)
    ax.set_yticks(np.arange(5, 91, 2))
    
ani = Player(fig, update, maxi=600)
plt.show()


import atexit
atexit.register(lambda: ser.close() if ser and ser.is_open else None)
